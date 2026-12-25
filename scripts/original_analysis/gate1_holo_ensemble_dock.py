import os
import json
import math
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
import numpy as np
import pandas as pd
from scipy.stats import spearmanr, pearsonr, wilcoxon
from sklearn.metrics import roc_auc_score
from rdkit import Chem
from rdkit.Chem.Scaffolds import MurckoScaffold
from rdkit.ML.Scoring.Scoring import CalcBEDROC, CalcEnrichment
from vina import Vina

BASE = "/workspace/abr-fabi-q1"
DOCK_DIR = f"{BASE}/gate1_docking"
REC_DIR = f"{DOCK_DIR}/inputs/receptors"
HOLO_REC_DIR = f"{DOCK_DIR}/inputs/receptors_holo"
LIG_DIR = f"{DOCK_DIR}/inputs/ligands"
APO_OUT_DIR = f"{DOCK_DIR}/outputs_apo"
OUT_DIR = f"{DOCK_DIR}/outputs_holo"
POSE_DIR = f"{OUT_DIR}/poses"
os.makedirs(POSE_DIR, exist_ok=True)

PDBS = ["4D44", "4ALK", "4CV1", "6YUR", "4ALI", "4CV0"]
NADP_PDBS = ["4D44", "4ALK", "6YUR", "4ALI"]
NADPH_PDBS = ["4CV1", "4CV0"]
NIC_ATOMS = {"N1N", "C2N", "C3N", "C4N", "C5N", "C6N", "C7N", "O7N", "N7N"}

with open(f"{HOLO_REC_DIR}/box_configs_true_holo.json") as f:
    BOX_CONFIGS = json.load(f)

# Extract nicotinamide ring heavy-atom coordinates from each holo PDB
NIC_COORDS = {}
for pdb_id in PDBS:
    cof = BOX_CONFIGS[pdb_id]["cofactor"]
    holo_pdb = f"{REC_DIR}/{pdb_id}_chainA_holo.pdb"
    coords = []
    for l in open(holo_pdb):
        if l.startswith(("ATOM  ", "HETATM")) and l[17:20].strip() == cof:
            aname = l[12:16].strip()
            if aname in NIC_ATOMS:
                coords.append([float(l[30:38]), float(l[38:46]), float(l[46:54])])
    assert len(coords) == 9, f"Expected 9 nicotinamide heavy atoms in {pdb_id}, got {len(coords)}"
    NIC_COORDS[pdb_id] = coords

df_paired = pd.read_csv(f"{BASE}/chembl_fabi_paired_ic50_mic.csv")
df_ext = pd.read_csv(f"{BASE}/acs_omega_2026_external_test.csv")

ligands = []
for _, r in df_paired.iterrows():
    lid = r["molecule_chembl_id"]
    ligands.append({
        "ligand_id": lid,
        "ligand_name": lid,
        "dataset": "ChEMBL_paired_184",
        "smiles": r["canonical_smiles"],
        "mw": float(r["mw"]),
        "pdbqt_path": f"{LIG_DIR}/{lid}.pdbqt",
    })
for _, r in df_ext.iterrows():
    smi = str(r.get("canonical_smiles", "")).strip()
    if smi and smi.lower() != "nan":
        lid = r["compound_id"]
        ligands.append({
            "ligand_id": lid,
            "ligand_name": r["compound_name"],
            "dataset": "ACS_Omega_2026_ext",
            "smiles": smi,
            "mw": float(r.get("calc_mw", 350.0)),
            "pdbqt_path": f"{LIG_DIR}/{lid}.pdbqt",
        })

def parse_pose1(pdbqt_str):
    aff = np.nan
    coords = []
    in_model1 = False
    has_model = "MODEL " in pdbqt_str
    for line in pdbqt_str.splitlines():
        if line.startswith("REMARK VINA RESULT:") and math.isnan(aff):
            parts = line.split()
            if len(parts) >= 4:
                aff = float(parts[3])
        if line.startswith("MODEL"):
            if line.strip().endswith("1"):
                in_model1 = True
            else:
                break
        elif line.startswith("ENDMDL") and in_model1:
            break
        elif (in_model1 or not has_model) and line.startswith(("ATOM  ", "HETATM")):
            atype = line[77:79].strip()
            if atype not in ("H", "HD"):
                coords.append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
    return aff, (np.array(coords) if coords else np.empty((0, 3)))

def compute_contacts(p_xyz, tyr_oh, cof_xyz, nic_xyz):
    if len(p_xyz) == 0:
        return np.nan, np.nan, np.nan
    d_tyr = float(np.min(np.linalg.norm(p_xyz - tyr_oh, axis=1)))
    d_cof = float(np.min(np.linalg.norm(p_xyz[:, None, :] - cof_xyz[None, :, :], axis=2)))
    d_nic = float(np.min(np.linalg.norm(p_xyz[:, None, :] - nic_xyz[None, :, :], axis=2)))
    return round(d_tyr, 3), round(d_cof, 3), round(d_nic, 3)

_VINA_CACHE = {}

def dock_batch_worker(args):
    pdb_id, batch = args
    cfg = BOX_CONFIGS[pdb_id]
    tyr_oh = np.array(cfg["tyr157_oh"])
    cof_xyz = np.array(cfg["cofactor_heavy_coords"])
    nic_xyz = np.array(NIC_COORDS[pdb_id])

    if pdb_id not in _VINA_CACHE:
        v = Vina(sf_name="vina", cpu=1, seed=42, verbosity=0)
        v.set_receptor(f"{HOLO_REC_DIR}/{pdb_id}_receptor_true_holo.pdbqt")
        v.compute_vina_maps(center=cfg["center"], box_size=cfg["size"])
        _VINA_CACHE[pdb_id] = v
    v = _VINA_CACHE[pdb_id]

    out = []
    for lig in batch:
        lid = lig["ligand_id"]
        pose_path = f"{POSE_DIR}/{lid}_{pdb_id}.pdbqt"
        if os.path.exists(pose_path) and os.path.getsize(pose_path) > 200:
            try:
                pstr = open(pose_path).read()
                aff, p_xyz = parse_pose1(pstr)
                if not math.isnan(aff) and len(p_xyz) > 0:
                    d_tyr, d_cof, d_nic = compute_contacts(p_xyz, tyr_oh, cof_xyz, nic_xyz)
                    out.append((lid, pdb_id, round(aff, 3), d_tyr, d_cof, d_nic, "cached"))
                    continue
            except Exception:
                pass
        try:
            v.set_ligand_from_file(lig["pdbqt_path"])
            if lig["mw"] > 700:
                v.dock(exhaustiveness=4, n_poses=3, max_evals=40000)
            else:
                v.dock(exhaustiveness=4, n_poses=3)
            aff = float(v.energies(n_poses=1)[0][0])
            pose_str = v.poses(n_poses=1)
            with open(pose_path, "w") as f:
                f.write(pose_str)
            _, p_xyz = parse_pose1(pose_str)
            d_tyr, d_cof, d_nic = compute_contacts(p_xyz, tyr_oh, cof_xyz, nic_xyz)
            out.append((lid, pdb_id, round(aff, 3), d_tyr, d_cof, d_nic, ""))
        except Exception as e:
            out.append((lid, pdb_id, np.nan, np.nan, np.nan, np.nan, str(e)))
    return out

if __name__ == "__main__":
    tasks = []
    for pdb_id in PDBS:
        for i in range(0, len(ligands), 6):
            tasks.append((pdb_id, ligands[i:i+6]))

    t0 = time.time()
    print(f"Running COFACTOR-RETAINED (R+) 6-PDB ensemble docking ({len(ligands)}x{len(PDBS)}={len(ligands)*len(PDBS)} pairs, {len(tasks)} batches) across 8 CPUs...", flush=True)
    all_res = []
    with ProcessPoolExecutor(max_workers=8) as ex:
        futs = [ex.submit(dock_batch_worker, t) for t in tasks]
        done = 0
        for fut in as_completed(futs):
            all_res.extend(fut.result())
            done += 1
            if done % 25 == 0 or done == len(tasks):
                n_cached = sum(1 for r in all_res if r[6] == "cached")
                print(f"  Progress: {done}/{len(tasks)} batches ({len(all_res)}/{len(ligands)*len(PDBS)} pairs, {n_cached} cached) in {time.time()-t0:.1f}s", flush=True)

    df_raw = pd.DataFrame(all_res, columns=["ligand_id", "pdb_id", "vina_aff", "d_tyr157_A", "d_cofactor_A", "d_nicotinamide_A", "status"])
    df_raw.to_csv(f"{OUT_DIR}/gate1_holo_all_1134_poses.csv", index=False)
    n_ok = int(df_raw["vina_aff"].notna().sum())
    print(f"COMPLETED: {n_ok}/{len(df_raw)} cofactor-retained (R+) dockings succeeded in {time.time()-t0:.1f}s.", flush=True)

    piv_aff = df_raw.pivot(index="ligand_id", columns="pdb_id", values="vina_aff")
    piv_tyr = df_raw.pivot(index="ligand_id", columns="pdb_id", values="d_tyr157_A")
    piv_cof = df_raw.pivot(index="ligand_id", columns="pdb_id", values="d_cofactor_A")
    piv_nic = df_raw.pivot(index="ligand_id", columns="pdb_id", values="d_nicotinamide_A")

    meta = pd.DataFrame(ligands)[["ligand_id", "ligand_name", "dataset", "smiles"]].set_index("ligand_id")
    ens = meta.join(piv_aff.add_prefix("vina_"))

    aff_mat = ens[[f"vina_{p}" for p in PDBS]].values
    ens["ensemble_min_kcal_mol"] = np.nanmin(aff_mat, axis=1)
    ens["ensemble_mean_kcal_mol"] = np.nanmean(aff_mat, axis=1)

    RT = 0.59248
    e_shift = aff_mat - np.nanmin(aff_mat, axis=1, keepdims=True)
    w_boltz = np.exp(-e_shift / RT)
    ens["ensemble_boltzmann_kcal_mol"] = np.nansum(aff_mat * w_boltz, axis=1) / np.nansum(w_boltz, axis=1)

    ranks = pd.DataFrame(index=ens.index)
    for p in PDBS:
        ranks[p] = ens[f"vina_{p}"].rank(ascending=True, method="average")
    ens["ensemble_harmonic_rank"] = len(PDBS) / np.sum(1.0 / ranks.values, axis=1)

    ens["nadp_mean_kcal_mol"] = ens[[f"vina_{p}" for p in NADP_PDBS]].mean(axis=1)
    ens["nadph_mean_kcal_mol"] = ens[[f"vina_{p}" for p in NADPH_PDBS]].mean(axis=1)
    ens["cofactor_pref_nadp_minus_nadph"] = ens["nadp_mean_kcal_mol"] - ens["nadph_mean_kcal_mol"]

    best_pdb_idx = np.nanargmin(aff_mat, axis=1)
    best_pdbs = [PDBS[i] for i in best_pdb_idx]
    ens["best_pdb"] = best_pdbs
    ens["best_pose_d_tyr157_OH_A"] = [piv_tyr.loc[lid, p] for lid, p in zip(ens.index, best_pdbs)]
    ens["best_pose_d_cofactor_A"] = [piv_cof.loc[lid, p] for lid, p in zip(ens.index, best_pdbs)]
    ens["best_pose_d_nicotinamide_A"] = [piv_nic.loc[lid, p] for lid, p in zip(ens.index, best_pdbs)]
    ens["mean_d_tyr157_OH_A"] = piv_tyr.loc[ens.index].mean(axis=1)
    ens["mean_d_cofactor_A"] = piv_cof.loc[ens.index].mean(axis=1)
    ens["mean_d_nicotinamide_A"] = piv_nic.loc[ens.index].mean(axis=1)
    ens["catalytic_contact_tyr157_le4A"] = ens["best_pose_d_tyr157_OH_A"] <= 4.0
    ens["cofactor_contact_le4A"] = ens["best_pose_d_cofactor_A"] <= 4.0
    ens["nicotinamide_contact_le4p5A"] = ens["best_pose_d_nicotinamide_A"] <= 4.5
    ens["cofactor_overlap_lt2A"] = ens["best_pose_d_cofactor_A"] < 2.0
    ens["n_pdbs_steric_clash_dg_gt0"] = (aff_mat > 0).sum(axis=1)

    ens["rank_4CV0"] = ens["vina_4CV0"].rank(ascending=True, method="min").astype(int)
    ens["rank_ensemble_boltzmann"] = ens["ensemble_boltzmann_kcal_mol"].rank(ascending=True, method="min").astype(int)
    ens["rank_ensemble_mean"] = ens["ensemble_mean_kcal_mol"].rank(ascending=True, method="min").astype(int)
    ens["rank_ensemble_harmonic"] = ens["ensemble_harmonic_rank"].rank(ascending=True, method="min").astype(int)

    for col in ens.select_dtypes(include=[np.number]).columns:
        if not col.startswith(("rank_", "n_pdbs_")):
            ens[col] = ens[col].round(3)

    ens = ens.reset_index()
    ens.to_csv(f"{OUT_DIR}/gate1_holo_ensemble_scores.csv", index=False)
    print(f"Saved {OUT_DIR}/gate1_holo_ensemble_scores.csv ({len(ens)} rows)", flush=True)
