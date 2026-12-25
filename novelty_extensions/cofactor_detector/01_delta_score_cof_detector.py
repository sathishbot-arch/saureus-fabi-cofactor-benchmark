"""Extension #3a: DeltaScore_cof = Score(R+) - Score(R-) cofactor-occupancy artifact detector.
Positive DeltaScore_cof = the ligand scored more favourably when the cofactor was removed."""
import os, json
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.metrics import roc_auc_score, average_precision_score, roc_curve
from rdkit import Chem
from rdkit.Chem.Scaffolds import MurckoScaffold

B = "/workspace/abr-fabi-q1"
OUT = f"{B}/novelty_extensions/cofactor_detector"
os.makedirs(OUT, exist_ok=True)
PDBS = ["4D44", "4ALK", "4CV1", "6YUR", "4ALI", "4CV0"]
NB = 5000; SEED = 42

hp = pd.read_csv(f"{B}/gate1_docking/outputs_holo/gate1_holo_all_1134_poses.csv")
apo_ens = pd.read_csv(f"{B}/gate1_docking/outputs_apo/gate1_ensemble_docking_scores.csv")
holo_ens = pd.read_csv(f"{B}/gate1_docking/outputs_holo/gate1_holo_ensemble_scores.csv")
paired = pd.read_csv(f"{B}/chembl_fabi_paired_ic50_mic.csv")
BOX = json.load(open(f"{B}/gate1_docking/inputs/receptors_holo/box_configs_true_holo.json"))

def pose1(path):
    coords = []; in1 = False; txt = open(path).read(); has = "MODEL " in txt
    for l in txt.splitlines():
        if l.startswith("MODEL"):
            if l.strip().endswith("1"): in1 = True
            else: break
        elif l.startswith("ENDMDL") and in1: break
        elif (in1 or not has) and l.startswith(("ATOM  ", "HETATM")):
            if l[77:79].strip() not in ("H", "HD"):
                coords.append([float(l[30:38]), float(l[38:46]), float(l[46:54])])
    return np.array(coords)

rows = []
for _, r in apo_ens.iterrows():
    for p in PDBS:
        xyz = pose1(f"{B}/gate1_docking/outputs_apo/poses/{r.ligand_id}_{p}.pdbqt")
        cof = np.array(BOX[p]["cofactor_heavy_coords"])
        d = float(np.min(np.linalg.norm(xyz[:, None] - cof[None], axis=2)))
        rows.append(dict(ligand_id=r.ligand_id, pdb_id=p, score_Rminus=float(r[f"vina_{p}"]), d_refcof_Rminus_A=round(d, 3)))
ap = pd.DataFrame(rows)
m = hp.rename(columns={"vina_aff": "score_Rplus", "d_cofactor_A": "d_refcof_Rplus_A"})[
    ["ligand_id", "pdb_id", "score_Rplus", "d_refcof_Rplus_A"]].merge(ap, on=["ligand_id", "pdb_id"])
assert len(m) == 1134
meta = holo_ens[["ligand_id", "ligand_name", "dataset", "smiles"]].copy()
scaf = dict(zip(paired.molecule_chembl_id, paired.bemis_murcko_scaffold))
def murcko(s):
    mol = Chem.MolFromSmiles(str(s)); return MurckoScaffold.MurckoScaffoldSmiles(mol=mol) if mol else "NA"
meta["scaffold"] = [scaf.get(l, murcko(s)) for l, s in zip(meta.ligand_id, meta.smiles)]
m = m.merge(meta, on="ligand_id")
m["delta_score_cof"] = (m.score_Rplus - m.score_Rminus).round(3)
# sanity: R+ distances recomputed from poses equal stored
chk = []
for _, r in m.sample(30, random_state=1).iterrows():
    xyz = pose1(f"{B}/gate1_docking/outputs_holo/poses/{r.ligand_id}_{r.pdb_id}.pdbqt")
    cof = np.array(BOX[r.pdb_id]["cofactor_heavy_coords"])
    chk.append(abs(np.min(np.linalg.norm(xyz[:, None] - cof[None], axis=2)) - r.d_refcof_Rplus_A))
assert max(chk) < 0.01, max(chk)

# ranks within each PDB across 189 ligands (1 = best = most negative score)
m["rank_Rminus"] = m.groupby("pdb_id").score_Rminus.rank(ascending=True, method="average")
m["rank_Rplus"] = m.groupby("pdb_id").score_Rplus.rank(ascending=True, method="average")
m["pct_rank_Rminus"] = m.rank_Rminus / 189.0
m["pct_rank_Rplus"] = m.rank_Rplus / 189.0
m["overlap_lt2A_Rminus"] = m.d_refcof_Rminus_A < 2.0
m["overlap_lt1p5A_Rminus"] = m.d_refcof_Rminus_A < 1.5
m["rank_inflation"] = (m.pct_rank_Rminus <= 0.20) & (m.pct_rank_Rplus > 0.50)
m["rank_shift_Rminus_minus_Rplus"] = m.rank_Rplus - m.rank_Rminus  # positive = ranked better in R-
m.to_csv(f"{OUT}/delta_score_cof_pose_pairs_1134.csv", index=False)

# ---------- compound-level aggregations ----------
def boltz(vals):
    vals = np.asarray(vals, float); RT = 0.59248
    w = np.exp(-(vals - vals.min()) / RT)
    return float(np.sum(vals * w) / np.sum(w))
comp = meta.copy()
for name, col in [("Rplus", "score_Rplus"), ("Rminus", "score_Rminus")]:
    piv = m.pivot(index="ligand_id", columns="pdb_id", values=col)
    comp[f"boltzmann_{name}"] = [boltz(piv.loc[l, PDBS].values) for l in comp.ligand_id]
    comp[f"mean_{name}"] = [float(piv.loc[l, PDBS].mean()) for l in comp.ligand_id]
comp["delta_score_cof_boltzmann"] = (comp.boltzmann_Rplus - comp.boltzmann_Rminus).round(3)
comp["delta_score_cof_mean"] = (comp.mean_Rplus - comp.mean_Rminus).round(3)
pivd = m.pivot(index="ligand_id", columns="pdb_id", values="d_refcof_Rminus_A")
comp["min_d_refcof_Rminus_A"] = [float(pivd.loc[l, PDBS].min()) for l in comp.ligand_id]
comp["n_pdb_overlap_lt2A_Rminus"] = [int((pivd.loc[l, PDBS] < 2.0).sum()) for l in comp.ligand_id]
comp["n_pdb_overlap_lt1p5A_Rminus"] = [int((pivd.loc[l, PDBS] < 1.5).sum()) for l in comp.ligand_id]
comp["any_overlap_lt2A_Rminus"] = comp.n_pdb_overlap_lt2A_Rminus > 0
comp["majority_overlap_lt2A_Rminus"] = comp.n_pdb_overlap_lt2A_Rminus >= 3
for name in ["boltzmann", "mean"]:
    comp[f"rank_{name}_Rminus"] = comp[f"{name}_Rminus"].rank(ascending=True, method="average")
    comp[f"rank_{name}_Rplus"] = comp[f"{name}_Rplus"].rank(ascending=True, method="average")
    comp[f"rank_inflation_{name}"] = (comp[f"rank_{name}_Rminus"] / 189 <= 0.20) & (comp[f"rank_{name}_Rplus"] / 189 > 0.50)
comp.to_csv(f"{OUT}/delta_score_cof_compound_level_189.csv", index=False)

# ---------- detection performance ----------
def cluster_boots(scaffolds, nb=NB, seed=SEED):
    scaf = np.asarray(scaffolds).astype(str); uniq = np.unique(scaf)
    by = {s: np.where(scaf == s)[0] for s in uniq}
    rng = np.random.default_rng(seed)
    return [np.concatenate([by[s] for s in rng.choice(uniq, len(uniq), replace=True)]) for _ in range(nb)]

def youden(y, s):
    fpr, tpr, thr = roc_curve(y, s)
    j = tpr - fpr
    k = int(np.argmax(j))
    return float(thr[k]), float(tpr[k]), float(1 - fpr[k])

def evaluate(df, score_col, label_col, unit):
    y = df[label_col].astype(int).values; s = df[score_col].astype(float).values
    out = dict(unit=unit, detector=score_col, label=label_col, n=len(df), n_positive=int(y.sum()), prevalence=round(float(y.mean()), 4))
    if y.sum() == 0 or y.sum() == len(y):
        out.update(roc_auc=np.nan); return out
    auc = roc_auc_score(y, s); pr = average_precision_score(y, s)
    thr, sens, spec = youden(y, s)
    boots = cluster_boots(df.scaffold.values)
    A, P = [], []
    for ix in boots:
        yy = y[ix]
        if yy.sum() == 0 or yy.sum() == len(yy): continue
        A.append(roc_auc_score(yy, s[ix])); P.append(average_precision_score(yy, s[ix]))
    out.update(roc_auc=round(float(auc), 4), roc_auc_ci_lo=round(float(np.percentile(A, 2.5)), 4), roc_auc_ci_hi=round(float(np.percentile(A, 97.5)), 4),
               pr_auc=round(float(pr), 4), pr_auc_ci_lo=round(float(np.percentile(P, 2.5)), 4), pr_auc_ci_hi=round(float(np.percentile(P, 97.5)), 4),
               youden_threshold=round(thr, 3), sensitivity=round(sens, 4), specificity=round(spec, 4))
    for t in [1.0, 1.5, 2.0]:
        pred = s >= t
        tp = int((pred & (y == 1)).sum()); fp = int((pred & (y == 0)).sum())
        fn = int((~pred & (y == 1)).sum()); tn = int((~pred & (y == 0)).sum())
        out[f"sens_at_{t}"] = round(tp / (tp + fn), 4) if tp + fn else np.nan
        out[f"spec_at_{t}"] = round(tn / (tn + fp), 4) if tn + fp else np.nan
        out[f"ppv_at_{t}"] = round(tp / (tp + fp), 4) if tp + fp else np.nan
    return out

perf = []
for lab in ["overlap_lt2A_Rminus", "overlap_lt1p5A_Rminus", "rank_inflation"]:
    perf.append(evaluate(m, "delta_score_cof", lab, "pose_pair_1134"))
    for p in PDBS:
        perf.append(evaluate(m[m.pdb_id == p], "delta_score_cof", lab, f"pose_pair_{p}"))
for agg in ["boltzmann", "mean"]:
    for lab in ["any_overlap_lt2A_Rminus", "majority_overlap_lt2A_Rminus", f"rank_inflation_{agg}"]:
        perf.append(evaluate(comp, f"delta_score_cof_{agg}", lab, f"compound_189_{agg}"))
perf = pd.DataFrame(perf)
perf.to_csv(f"{OUT}/delta_score_cof_detection_performance.csv", index=False)

# correlation of delta score with overlap distance in R-
corr = []
for p in PDBS + ["all"]:
    d = m if p == "all" else m[m.pdb_id == p]
    corr.append(dict(pdb_id=p, spearman_delta_vs_dRminus=round(float(spearmanr(d.delta_score_cof, d.d_refcof_Rminus_A)[0]), 4),
                     median_delta_overlap=round(float(d.loc[d.overlap_lt2A_Rminus, "delta_score_cof"].median()), 3) if d.overlap_lt2A_Rminus.any() else np.nan,
                     median_delta_no_overlap=round(float(d.loc[~d.overlap_lt2A_Rminus, "delta_score_cof"].median()), 3),
                     n_overlap_lt2A_Rminus=int(d.overlap_lt2A_Rminus.sum()), n_overlap_lt2A_Rplus=int((d.d_refcof_Rplus_A < 2.0).sum()),
                     n_rank_inflation=int(d.rank_inflation.sum()), median_delta=round(float(d.delta_score_cof.median()), 3)))
corr = pd.DataFrame(corr)
corr.to_csv(f"{OUT}/delta_score_cof_by_pdb_summary.csv", index=False)

ext = comp[comp.dataset == "ACS_Omega_2026_ext"].copy()
ext_pairs = m[m.dataset == "ACS_Omega_2026_ext"][["ligand_id", "ligand_name", "pdb_id", "score_Rplus", "score_Rminus", "delta_score_cof",
                                                 "d_refcof_Rplus_A", "d_refcof_Rminus_A", "rank_Rplus", "rank_Rminus", "overlap_lt2A_Rminus", "rank_inflation"]]
ext.to_csv(f"{OUT}/external5_delta_score_cof_compound.csv", index=False)
ext_pairs.to_csv(f"{OUT}/external5_delta_score_cof_pose_pairs.csv", index=False)

pd.set_option("display.width", 260); pd.set_option("display.max_columns", 40); pd.set_option("display.max_rows", 200)
print(corr.to_string())
print(perf[["unit", "label", "n_positive", "prevalence", "roc_auc", "roc_auc_ci_lo", "roc_auc_ci_hi", "pr_auc", "pr_auc_ci_lo", "pr_auc_ci_hi", "youden_threshold", "sensitivity", "specificity", "sens_at_1.5", "spec_at_1.5"]].to_string())
print(ext[["ligand_id", "ligand_name", "boltzmann_Rplus", "boltzmann_Rminus", "delta_score_cof_boltzmann", "mean_Rplus", "mean_Rminus", "delta_score_cof_mean", "n_pdb_overlap_lt2A_Rminus", "rank_boltzmann_Rminus", "rank_boltzmann_Rplus"]].to_string())
print(ext_pairs.sort_values(["ligand_id", "pdb_id"]).to_string())
