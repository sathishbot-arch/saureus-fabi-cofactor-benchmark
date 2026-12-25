import os
import json
import math
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from rdkit import Chem
from rdkit.ML.Scoring.Scoring import CalcBEDROC, CalcEnrichment
from vina import Vina

BASE = "/workspace/abr-fabi-q1"
DOCK_DIR = f"{BASE}/gate1_docking"
REC_DIR = f"{DOCK_DIR}/inputs/receptors"
LIG_DIR = f"{DOCK_DIR}/inputs/ligands"
OUT_DIR = f"{DOCK_DIR}/outputs"
POSE_DIR = f"{OUT_DIR}/poses"

PDBS = ["4D44", "4ALK", "4CV1", "6YUR", "4ALI", "4CV0"]
NADP_PDBS = ["4D44", "4ALK", "6YUR", "4ALI"]
NADPH_PDBS = ["4CV1", "4CV0"]

with open(f"{REC_DIR}/box_configs.json") as f:
    BOX_CONFIGS = json.load(f)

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

def compute_contacts(p_xyz, tyr_oh, cof_xyz):
    if len(p_xyz) == 0:
        return np.nan, np.nan
    d_tyr = float(np.min(np.linalg.norm(p_xyz - tyr_oh, axis=1)))
    diff = p_xyz[:, None, :] - cof_xyz[None, :, :]
    d_cof = float(np.min(np.linalg.norm(diff, axis=2)))
    return round(d_tyr, 3), round(d_cof, 3)

# Worker caches Vina receptor maps per process so maps are computed only ONCE per (worker, pdb_id)
_VINA_CACHE = {}

def dock_batch_worker(args):
    pdb_id, batch = args
    cfg = BOX_CONFIGS[pdb_id]
    tyr_oh = np.array(cfg["tyr157_oh"])
    cof_xyz = np.array(cfg["cofactor_heavy_coords"])

    if pdb_id not in _VINA_CACHE:
        v = Vina(sf_name="vina", cpu=1, seed=42, verbosity=0)
        v.set_receptor(f"{REC_DIR}/{pdb_id}_receptor_holo.pdbqt")
        v.compute_vina_maps(center=cfg["center"], box_size=cfg["size"])
        _VINA_CACHE[pdb_id] = v
    v = _VINA_CACHE[pdb_id]

    out = []
    for lig in batch:
        lid = lig["ligand_id"]
        pose_path = f"{POSE_DIR}/{lid}_{pdb_id}.pdbqt"
        # Resume from existing pose if already saved & valid
        if os.path.exists(pose_path) and os.path.getsize(pose_path) > 200:
            try:
                pstr = open(pose_path).read()
                aff, p_xyz = parse_pose1(pstr)
                if not math.isnan(aff) and len(p_xyz) > 0:
                    d_tyr, d_cof = compute_contacts(p_xyz, tyr_oh, cof_xyz)
                    out.append((lid, pdb_id, round(aff, 3), d_tyr, d_cof, "cached"))
                    continue
            except Exception:
                pass
        try:
            v.set_ligand_from_file(lig["pdbqt_path"])
            # Use exhaustiveness=4 for fast ensemble screening; cap max_evals on giant MW>700 macrocycles
            if lig["mw"] > 700:
                v.dock(exhaustiveness=4, n_poses=3, max_evals=40000)
            else:
                v.dock(exhaustiveness=4, n_poses=3)
            aff = float(v.energies(n_poses=1)[0][0])
            pose_str = v.poses(n_poses=1)
            with open(pose_path, "w") as f:
                f.write(pose_str)
            _, p_xyz = parse_pose1(pose_str)
            d_tyr, d_cof = compute_contacts(p_xyz, tyr_oh, cof_xyz)
            out.append((lid, pdb_id, round(aff, 3), d_tyr, d_cof, ""))
        except Exception as e:
            out.append((lid, pdb_id, np.nan, np.nan, np.nan, str(e)))
    return out

# Fine-grained batches of 6 ligands per task so all 8 workers stay 100% busy
tasks = []
for pdb_id in PDBS:
    for i in range(0, len(ligands), 6):
        tasks.append((pdb_id, ligands[i:i+6]))

t0 = time.time()
print(f"Running resume-aware 6-PDB ensemble docking ({len(ligands)}x{len(PDBS)}={len(ligands)*len(PDBS)} pairs, {len(tasks)} micro-batches) across 8 CPUs...", flush=True)
all_res = []
with ProcessPoolExecutor(max_workers=8) as ex:
    futs = [ex.submit(dock_batch_worker, t) for t in tasks]
    done = 0
    for fut in as_completed(futs):
        all_res.extend(fut.result())
        done += 1
        if done % 30 == 0 or done == len(tasks):
            n_cached = sum(1 for r in all_res if r[5] == "cached")
            print(f"  Progress: {done}/{len(tasks)} batches ({len(all_res)}/{len(ligands)*len(PDBS)} pairs, {n_cached} cached) in {time.time()-t0:.1f}s", flush=True)

df_raw = pd.DataFrame(all_res, columns=["ligand_id", "pdb_id", "vina_aff", "d_tyr157_A", "d_cofactor_A", "status"])
n_ok = df_raw["vina_aff"].notna().sum()
print(f"COMPLETED: {n_ok}/{len(df_raw)} dockings succeeded in {time.time()-t0:.1f}s.", flush=True)

piv_aff = df_raw.pivot(index="ligand_id", columns="pdb_id", values="vina_aff")
piv_tyr = df_raw.pivot(index="ligand_id", columns="pdb_id", values="d_tyr157_A")
piv_cof = df_raw.pivot(index="ligand_id", columns="pdb_id", values="d_cofactor_A")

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
ens["catalytic_contact_tyr157_lt4A"] = ens["best_pose_d_tyr157_OH_A"] < 4.0
ens["cofactor_contact_lt4A"] = ens["best_pose_d_cofactor_A"] < 4.0

ens["rank_4CV0"] = ens["vina_4CV0"].rank(ascending=True, method="min").astype(int)
ens["rank_ensemble_boltzmann"] = ens["ensemble_boltzmann_kcal_mol"].rank(ascending=True, method="min").astype(int)
ens["rank_ensemble_mean"] = ens["ensemble_mean_kcal_mol"].rank(ascending=True, method="min").astype(int)

for col in ens.select_dtypes(include=[np.number]).columns:
    if not col.startswith("rank_"):
        ens[col] = ens[col].round(3)

ens = ens.reset_index()
ens.to_csv(f"{OUT_DIR}/gate1_ensemble_docking_scores.csv", index=False)
print(f"Saved {OUT_DIR}/gate1_ensemble_docking_scores.csv ({len(ens)} rows)")

# Benchmark evaluation on 134 exact-MIC paired ChEMBL compounds
df_eval = df_paired[df_paired["has_exact_mic"]].merge(
    ens, left_on="molecule_chembl_id", right_on="ligand_id", how="inner"
)

def eval_metrics(df_sub, score_col):
    pred = -df_sub[score_col].values
    rho_ic50, p_ic50 = spearmanr(pred, df_sub["median_pIC50_Ki"].values)
    rho_mic, p_mic = spearmanr(pred, df_sub["median_pMIC_all"].values)
    is_act = (df_sub["median_MIC_ug_mL_all"].values <= 8.0).astype(int)
    order = np.argsort(-pred)
    ranked = [[float(pred[i]), int(is_act[i])] for i in order]
    bedroc20 = CalcBEDROC(ranked, 1, 20.0)
    efs = CalcEnrichment(ranked, 1, [0.01, 0.05, 0.10])
    return {
        "n": len(df_sub),
        "n_active_MIC_le8": int(is_act.sum()),
        "rho_pIC50": round(float(rho_ic50), 4),
        "p_pIC50": f"{p_ic50:.2e}",
        "rho_pMIC": round(float(rho_mic), 4),
        "p_pMIC": f"{p_mic:.2e}",
        "BEDROC_20": round(float(bedroc20), 4),
        "EF_1pct": round(float(efs[0]), 3),
        "EF_5pct": round(float(efs[1]), 3),
        "EF_10pct": round(float(efs[2]), 3),
    }

print("\\n=== GATE 1 BENCHMARK METRICS (134 Exact-MIC Paired ChEMBL Compounds) ===")
metrics_summary = {}
for col in ["vina_4CV0", "vina_4CV1", "vina_4D44", "vina_6YUR", "ensemble_min_kcal_mol", "ensemble_mean_kcal_mol", "ensemble_boltzmann_kcal_mol", "ensemble_harmonic_rank"]:
    if col == "ensemble_harmonic_rank":
        # lower harmonic rank = better, same sign convention as kcal/mol
        pass
    m = eval_metrics(df_eval, col)
    metrics_summary[col] = m
    print(f"{col:28s}: rho(pIC50)={m['rho_pIC50']:+.4f} (p={m['p_pIC50']}) | rho(pMIC)={m['rho_pMIC']:+.4f} (p={m['p_pMIC']}) | BEDROC20={m['BEDROC_20']:.4f} | EF1%={m['EF_1pct']:.2f} | EF5%={m['EF_5pct']:.2f}")

# 5-fold Bemis-Murcko scaffold split
scaf_groups = df_eval.groupby("bemis_murcko_scaffold").size().sort_values(ascending=False)
folds = [[] for _ in range(5)]
fold_sizes = [0]*5
for scaf, cnt in scaf_groups.items():
    k = int(np.argmin(fold_sizes))
    folds[k].append(scaf)
    fold_sizes[k] += cnt

print("\\n=== 5-FOLD BEMIS-MURCKO SCAFFOLD-SPLIT MEAN ± SD ===")
scaf_summary = {}
for col in ["vina_4CV0", "ensemble_mean_kcal_mol", "ensemble_boltzmann_kcal_mol"]:
    rhos_ic, rhos_mic, bds, ef5s = [], [], [], []
    for k in range(5):
        sub = df_eval[df_eval["bemis_murcko_scaffold"].isin(folds[k])]
        m = eval_metrics(sub, col)
        rhos_ic.append(m["rho_pIC50"])
        rhos_mic.append(m["rho_pMIC"])
        bds.append(m["BEDROC_20"])
        ef5s.append(m["EF_5pct"])
    scaf_summary[col] = {
        "rho_pIC50_mean": round(float(np.mean(rhos_ic)), 4), "rho_pIC50_sd": round(float(np.std(rhos_ic)), 4),
        "rho_pMIC_mean": round(float(np.mean(rhos_mic)), 4), "rho_pMIC_sd": round(float(np.std(rhos_mic)), 4),
        "BEDROC20_mean": round(float(np.mean(bds)), 4), "BEDROC20_sd": round(float(np.std(bds)), 4),
        "EF5_mean": round(float(np.mean(ef5s)), 3), "EF5_sd": round(float(np.std(ef5s)), 3),
    }
    s = scaf_summary[col]
    print(f"{col:28s}: rho(pIC50)={s['rho_pIC50_mean']:+.4f}±{s['rho_pIC50_sd']:.4f} | rho(pMIC)={s['rho_pMIC_mean']:+.4f}±{s['rho_pMIC_sd']:.4f} | BEDROC20={s['BEDROC20_mean']:.4f}±{s['BEDROC20_sd']:.4f} | EF5%={s['EF5_mean']:.2f}±{s['EF5_sd']:.2f}")

print("\\n=== ACS OMEGA 2026 EXTERNAL COMPOUNDS (Ranked among all 189 compounds) ===")
ext_res = ens[ens["dataset"] == "ACS_Omega_2026_ext"][[
    "ligand_id", "ligand_name", "vina_4CV0", "ensemble_min_kcal_mol", "ensemble_mean_kcal_mol",
    "ensemble_boltzmann_kcal_mol", "best_pdb", "best_pose_d_tyr157_OH_A", "best_pose_d_cofactor_A",
    "rank_4CV0", "rank_ensemble_boltzmann", "cofactor_pref_nadp_minus_nadph"
]]
print(ext_res.to_string(index=False))

with open(f"{OUT_DIR}/gate1_benchmark_metrics.json", "w") as f:
    json.dump({"overall_134": metrics_summary, "scaffold_5fold": scaf_summary}, f, indent=2)
