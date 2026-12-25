"""Extension #1: native-ligand redocking (exhaustiveness=16, n_poses=9, seed=42) into
native R+ and redox-swapped R+ receptors, plus the full 189 x 6 swapped-receptor screen
(exhaustiveness=4, n_poses=3, seed=42, 4 workers, resume-aware)."""
import os, json, math, time, sys
from concurrent.futures import ProcessPoolExecutor, as_completed
import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem import AllChem
from meeko import MoleculePreparation, PDBQTWriterLegacy, PDBQTMolecule, RDKitMolCreate
from vina import Vina

BASE = "/workspace/abr-fabi-q1"
REC_DIR = f"{BASE}/gate1_docking/inputs/receptors"
HOLO = f"{BASE}/gate1_docking/inputs/receptors_holo"
LIG_DIR = f"{BASE}/gate1_docking/inputs/ligands"
SWAPDIR = f"{BASE}/novelty_extensions/receptors_redox_swap"
OUT = f"{BASE}/novelty_extensions/redox_swap"
POSE_DIR = f"{OUT}/poses_swap"
os.makedirs(POSE_DIR, exist_ok=True)
SPECS = [("4D44", "NAP", "JA3"), ("4ALK", "NAP", "E9P"), ("4CV1", "NDP", "PT6"),
         ("6YUR", "NAP", "F9T"), ("4ALI", "NAP", "TCL"), ("4CV0", "NDP", "PT6")]
SW = {"NAP": "NDP", "NDP": "NAP"}
PDBS = [s[0] for s in SPECS]
BOX = json.load(open(f"{HOLO}/box_configs_true_holo.json"))

def swap_rec(p, nat):
    return f"{SWAPDIR}/{p}_receptor_Rplus_redoxswap_{nat}to{SW[nat]}.pdbqt"

def symmetry_rmsd_heavy(ref_mol, docked_mol):
    ref = Chem.RemoveHs(ref_mol); prb = Chem.RemoveHs(docked_mol)
    matches = ref.GetSubstructMatches(prb, uniquify=False)
    if not matches:
        ref_s = Chem.Mol(ref); prb_s = Chem.Mol(prb)
        for m_ in (ref_s, prb_s):
            for b in m_.GetBonds():
                b.SetBondType(Chem.BondType.SINGLE); b.SetIsAromatic(False)
            for a in m_.GetAtoms():
                a.SetIsAromatic(False)
        matches = ref_s.GetSubstructMatches(prb_s, uniquify=False)
    if not matches:
        return float("nan")
    rc = ref.GetConformer(); pc = prb.GetConformer()
    best = float("inf")
    for m in matches:
        sq = 0.0
        for pi, ri in enumerate(m):
            p1 = rc.GetAtomPosition(ri); p2 = pc.GetAtomPosition(pi)
            sq += (p1.x-p2.x)**2 + (p1.y-p2.y)**2 + (p1.z-p2.z)**2
        best = min(best, math.sqrt(sq / len(m)))
    return best

def redock():
    prep = MoleculePreparation()
    rows = []
    stored = pd.read_csv(f"{BASE}/gate1_docking/outputs_holo/gate1_holo_redocking_validation.csv").set_index("pdb_id")
    for p, nat, lig in SPECS:
        ref_mol = Chem.SDMolSupplier(f"{REC_DIR}/{p}_native_{lig}.sdf", removeHs=True)[0]
        smi = Chem.MolToSmiles(ref_mol)
        m3d = Chem.AddHs(Chem.MolFromSmiles(smi))
        params = AllChem.ETKDGv3(); params.randomSeed = 42
        AllChem.EmbedMolecule(m3d, params); AllChem.MMFFOptimizeMolecule(m3d)
        s_, ok, err = PDBQTWriterLegacy.write_string(prep.prepare(m3d)[0])
        assert ok
        for state, rec in [("R+_native", f"{HOLO}/{p}_receptor_true_holo.pdbqt"), ("R+_swap", swap_rec(p, nat))]:
            v = Vina(sf_name="vina", cpu=8, seed=42, verbosity=0)
            v.set_receptor(rec); v.set_ligand_from_string(s_)
            v.compute_vina_maps(center=BOX[p]["center"], box_size=BOX[p]["size"])
            v.dock(exhaustiveness=16, n_poses=9)
            en = v.energies(n_poses=9); poses = v.poses(n_poses=9)
            open(f"{OUT}/redock_{state.replace('+', 'plus')}_{p}_{lig}.pdbqt", "w").write(poses)
            dm = RDKitMolCreate.from_pdbqt_mol(PDBQTMolecule(poses, skip_typing=True))[0]
            rms = []
            for cid in range(dm.GetNumConformers()):
                one = Chem.Mol(dm); one.RemoveAllConformers(); one.AddConformer(dm.GetConformer(cid), assignId=True)
                rms.append(symmetry_rmsd_heavy(ref_mol, one))
            rows.append(dict(pdb_id=p, native_cofactor=nat, receptor_state=state,
                             cofactor_in_receptor=nat if state == "R+_native" else SW[nat], native_ligand=lig,
                             n_poses_returned=len(en), top1_vina_score=round(float(en[0][0]), 3),
                             top1_rmsd_A=round(rms[0], 3), best_of_3_rmsd_A=round(min(rms[:3]), 3),
                             best_of_9_rmsd_A=round(min(rms), 3), top1_success_lt2A=bool(rms[0] < 2.0),
                             all_pose_rmsds=" ".join(f"{x:.3f}" for x in rms), poses_pdbqt_sha=hash(poses)))
            if state == "R+_native":
                rows[-1]["stored_clean_Rplus_top1_rmsd_A"] = float(stored.loc[p, "top1_heavy_atom_rmsd_A"])
                rows[-1]["stored_clean_Rplus_top1_score"] = float(stored.loc[p, "top1_vina_affinity_kcal_mol"])
                stored_pose = open(f"{BASE}/gate1_docking/outputs_holo/poses/redock_holo_{p}_{lig}.pdbqt").read()
                rows[-1]["rerun_identical_to_stored_pose_file"] = (stored_pose == poses)
    df = pd.DataFrame(rows)
    df.to_csv(f"{OUT}/redocking_native_vs_redoxswap.csv", index=False)
    pd.set_option("display.width", 250); pd.set_option("display.max_columns", 30)
    print(df.drop(columns=["all_pose_rmsds"]).to_string())

def parse_pose1(pdbqt_str):
    aff = np.nan; coords = []; in1 = False; has = "MODEL " in pdbqt_str
    for line in pdbqt_str.splitlines():
        if line.startswith("REMARK VINA RESULT:") and math.isnan(aff):
            aff = float(line.split()[3])
        if line.startswith("MODEL"):
            if line.strip().endswith("1"): in1 = True
            else: break
        elif line.startswith("ENDMDL") and in1: break
        elif (in1 or not has) and line.startswith(("ATOM  ", "HETATM")):
            if line[77:79].strip() not in ("H", "HD"):
                coords.append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
    return aff, np.array(coords) if coords else np.empty((0, 3))

NIC = {"N1N", "C2N", "C3N", "C4N", "C5N", "C6N", "C7N", "O7N", "N7N"}
def nic_coords(p):
    cof = BOX[p]["cofactor"]
    c = [[float(l[30:38]), float(l[38:46]), float(l[46:54])] for l in open(f"{REC_DIR}/{p}_chainA_holo.pdb")
         if l.startswith(("ATOM  ", "HETATM")) and l[17:20].strip() == cof and l[12:16].strip() in NIC]
    assert len(c) == 9
    return np.array(c)

LIGS = []
paired = pd.read_csv(f"{BASE}/chembl_fabi_paired_ic50_mic.csv")
ext = pd.read_csv(f"{BASE}/acs_omega_2026_external_test.csv")
for _, r in paired.iterrows():
    LIGS.append((r["molecule_chembl_id"], float(r["mw"])))
for _, r in ext.iterrows():
    smi = str(r.get("canonical_smiles", "")).strip()
    if smi and smi.lower() != "nan":
        LIGS.append((r["compound_id"], float(r.get("calc_mw", 350.0))))

_C = {}
def worker(args):
    p, batch = args
    nat = BOX[p]["cofactor"]
    if p not in _C:
        v = Vina(sf_name="vina", cpu=1, seed=42, verbosity=0)
        v.set_receptor(swap_rec(p, nat))
        v.compute_vina_maps(center=BOX[p]["center"], box_size=BOX[p]["size"])
        _C[p] = v
    v = _C[p]
    tyr = np.array(BOX[p]["tyr157_oh"]); cof = np.array(BOX[p]["cofactor_heavy_coords"]); nic = nic_coords(p)
    out = []
    for lid, mw in batch:
        pp = f"{POSE_DIR}/{lid}_{p}.pdbqt"
        if os.path.exists(pp) and os.path.getsize(pp) > 200:
            aff, xyz = parse_pose1(open(pp).read())
            if not math.isnan(aff) and len(xyz):
                out.append((lid, p, round(aff, 3), *contacts(xyz, tyr, cof, nic), "cached")); continue
        try:
            v.set_ligand_from_file(f"{LIG_DIR}/{lid}.pdbqt")
            if mw > 700: v.dock(exhaustiveness=4, n_poses=3, max_evals=40000)
            else: v.dock(exhaustiveness=4, n_poses=3)
            aff = float(v.energies(n_poses=1)[0][0])
            ps = v.poses(n_poses=1)
            open(pp, "w").write(ps)
            _, xyz = parse_pose1(ps)
            out.append((lid, p, round(aff, 3), *contacts(xyz, tyr, cof, nic), ""))
        except Exception as e:
            out.append((lid, p, np.nan, np.nan, np.nan, np.nan, str(e)))
    return out

def contacts(xyz, tyr, cof, nic):
    if len(xyz) == 0: return (np.nan, np.nan, np.nan)
    return (round(float(np.min(np.linalg.norm(xyz - tyr, axis=1))), 3),
            round(float(np.min(np.linalg.norm(xyz[:, None] - cof[None], axis=2))), 3),
            round(float(np.min(np.linalg.norm(xyz[:, None] - nic[None], axis=2))), 3))

def screen():
    tasks = [(p, LIGS[i:i+6]) for p in PDBS for i in range(0, len(LIGS), 6)]
    t0 = time.time(); res = []
    print(f"ligands={len(LIGS)} tasks={len(tasks)}", flush=True)
    with ProcessPoolExecutor(max_workers=4) as ex:
        futs = [ex.submit(worker, t) for t in tasks]
        for i, f in enumerate(as_completed(futs)):
            res.extend(f.result())
            if (i+1) % 20 == 0 or i+1 == len(tasks):
                print(f"{i+1}/{len(tasks)} batches, {len(res)} poses, {time.time()-t0:.0f}s", flush=True)
    df = pd.DataFrame(res, columns=["ligand_id", "pdb_id", "vina_aff", "d_tyr157_A", "d_cofactor_A", "d_nicotinamide_A", "status"])
    df = df.sort_values(["pdb_id", "ligand_id"]).reset_index(drop=True)
    df.to_csv(f"{OUT}/redoxswap_all_1134_poses.csv", index=False)
    print("done", len(df), "nan", int(df.vina_aff.isna().sum()), f"{time.time()-t0:.0f}s", flush=True)

if __name__ == "__main__":
    if sys.argv[1] == "redock": redock()
    elif sys.argv[1] == "screen": screen()
