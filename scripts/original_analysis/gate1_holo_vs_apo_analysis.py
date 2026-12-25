import os
import json
import numpy as np
import pandas as pd
from scipy.stats import spearmanr, pearsonr, wilcoxon
from sklearn.metrics import roc_auc_score
from rdkit.ML.Scoring.Scoring import CalcBEDROC, CalcEnrichment

BASE = "/workspace/abr-fabi-q1"
DOCK_DIR = f"{BASE}/gate1_docking"
APO_DIR = f"{DOCK_DIR}/outputs_apo"
HOLO_DIR = f"{DOCK_DIR}/outputs_holo"

PDBS = ["4D44", "4ALK", "4CV1", "6YUR", "4ALI", "4CV0"]
NADP_PDBS = ["4D44", "4ALK", "6YUR", "4ALI"]
NADPH_PDBS = ["4CV1", "4CV0"]

df_paired = pd.read_csv(f"{BASE}/chembl_fabi_paired_ic50_mic.csv")
df_ext = pd.read_csv(f"{BASE}/acs_omega_2026_external_test.csv")
apo = pd.read_csv(f"{APO_DIR}/gate1_ensemble_docking_scores.csv")
holo = pd.read_csv(f"{HOLO_DIR}/gate1_holo_ensemble_scores.csv")
holo_poses = pd.read_csv(f"{HOLO_DIR}/gate1_holo_all_1134_poses.csv")

# Also extract apo pose-level cofactor overlap (<2.0A) and nicotinamide distances directly from outputs_apo/poses
with open(f"{DOCK_DIR}/inputs/receptors/box_configs.json") as f:
    BOX_CFG = json.load(f)

NIC_ATOMS = {"N1N", "C2N", "C3N", "C4N", "C5N", "C6N", "C7N", "O7N", "N7N"}
NIC_COORDS = {}
for p in PDBS:
    cof = BOX_CFG[p]["cofactor"]
    coords = []
    for l in open(f"{DOCK_DIR}/inputs/receptors/{p}_chainA_holo.pdb"):
        if l.startswith(("ATOM  ", "HETATM")) and l[17:20].strip() == cof and l[12:16].strip() in NIC_ATOMS:
            coords.append([float(l[30:38]), float(l[38:46]), float(l[46:54])])
    NIC_COORDS[p] = np.array(coords)

def parse_pose1_coords(path):
    coords = []
    in_m1 = False
    txt = open(path).read()
    has_m = "MODEL " in txt
    for l in txt.splitlines():
        if l.startswith("MODEL"):
            if l.strip().endswith("1"):
                in_m1 = True
            else:
                break
        elif l.startswith("ENDMDL") and in_m1:
            break
        elif (in_m1 or not has_m) and l.startswith(("ATOM  ", "HETATM")):
            if l[77:79].strip() not in ("H", "HD"):
                coords.append([float(l[30:38]), float(l[38:46]), float(l[46:54])])
    return np.array(coords) if coords else np.empty((0, 3))

apo_pose_rows = []
for lid in apo["ligand_id"]:
    for p in PDBS:
        path = f"{APO_DIR}/poses/{lid}_{p}.pdbqt"
        xyz = parse_pose1_coords(path)
        tyr = np.array(BOX_CFG[p]["tyr157_oh"])
        cof = np.array(BOX_CFG[p]["cofactor_heavy_coords"])
        nic = NIC_COORDS[p]
        d_tyr = float(np.min(np.linalg.norm(xyz - tyr, axis=1)))
        d_cof = float(np.min(np.linalg.norm(xyz[:, None, :] - cof[None, :, :], axis=2)))
        d_nic = float(np.min(np.linalg.norm(xyz[:, None, :] - nic[None, :, :], axis=2)))
        aff = float(apo.loc[apo["ligand_id"] == lid, f"vina_{p}"].values[0])
        apo_pose_rows.append((lid, p, aff, round(d_tyr, 3), round(d_cof, 3), round(d_nic, 3)))
apo_poses = pd.DataFrame(apo_pose_rows, columns=["ligand_id", "pdb_id", "vina_aff", "d_tyr157_A", "d_cofactor_A", "d_nicotinamide_A"])

# Merge with paired ChEMBL metadata
df_holo_184 = df_paired.merge(holo, left_on="molecule_chembl_id", right_on="ligand_id", how="inner")
df_apo_184 = df_paired.merge(apo, left_on="molecule_chembl_id", right_on="ligand_id", how="inner")
assert len(df_holo_184) == 184 and len(df_apo_184) == 184

df_holo_134 = df_holo_184[df_holo_184["has_exact_mic"] == True].copy().reset_index(drop=True)
df_apo_134 = df_apo_184[df_apo_184["has_exact_mic"] == True].copy().reset_index(drop=True)
assert len(df_holo_134) == 134 and len(df_apo_134) == 134
assert (df_holo_134["molecule_chembl_id"].values == df_apo_134["molecule_chembl_id"].values).all()

# Active definition: MIC <= 8 ug/mL
df_holo_134["is_active"] = (df_holo_134["median_MIC_ug_mL_all"] <= 8.0).astype(int)
df_apo_134["is_active"] = (df_apo_134["median_MIC_ug_mL_all"] <= 8.0).astype(int)

RNG = np.random.default_rng(42)
N_BOOT = 1000

def boot_ci_corr(x, y, func=spearmanr, n_boot=N_BOOT):
    n = len(x)
    stat, pval = func(x, y)
    idx = RNG.integers(0, n, size=(n_boot, n))
    vals = []
    for b in idx:
        r, _ = func(x[b], y[b])
        if np.isfinite(r):
            vals.append(r)
    lo, hi = np.percentile(vals, [2.5, 97.5])
    return {"stat": round(float(stat), 4), "p": float(f"{pval:.3e}"), "ci95": [round(float(lo), 4), round(float(hi), 4)]}

def paired_boot_delta_rho(x_holo, x_apo, y, n_boot=N_BOOT):
    n = len(y)
    r_h, _ = spearmanr(x_holo, y)
    r_a, _ = spearmanr(x_apo, y)
    obs = float(r_h - r_a)
    rng = np.random.default_rng(42)
    idx = rng.integers(0, n, size=(n_boot, n))
    diffs = []
    for b in idx:
        rh, _ = spearmanr(x_holo[b], y[b])
        ra, _ = spearmanr(x_apo[b], y[b])
        if np.isfinite(rh) and np.isfinite(ra):
            diffs.append(rh - ra)
    diffs = np.array(diffs)
    lo, hi = np.percentile(diffs, [2.5, 97.5])
    # Two-sided bootstrap p-value
    p_two = float(2.0 * min(np.mean(diffs <= 0), np.mean(diffs >= 0)))
    p_two = min(1.0, max(p_two, 1.0 / n_boot))
    return {
        "rho_holo": round(float(r_h), 4),
        "rho_apo": round(float(r_a), 4),
        "delta_rho": round(obs, 4),
        "ci95": [round(float(lo), 4), round(float(hi), 4)],
        "p_boot_2sided": round(p_two, 4),
    }

def eval_col(df, col, score_sign=-1.0):
    # score_sign = -1.0 because more negative Vina energy (or lower rank) = better
    s = score_sign * df[col].values.astype(float)
    y_ic = df["median_pIC50_Ki"].values.astype(float)
    res = {
        "spearman_pIC50": boot_ci_corr(s, y_ic, spearmanr),
        "pearson_pIC50": boot_ci_corr(s, y_ic, pearsonr),
    }
    if "is_active" in df.columns:
        y_mic = df["median_pMIC_all"].values.astype(float)
        y_act = df["is_active"].values.astype(int)
        res["spearman_pMIC"] = boot_ci_corr(s, y_mic, spearmanr)
        res["pearson_pMIC"] = boot_ci_corr(s, y_mic, pearsonr)
        res["roc_auc"] = round(float(roc_auc_score(y_act, s)), 4)
        # RDKit BEDROC & EF require list sorted descending by score
        order = np.argsort(-s)
        ranked = [(float(s[i]), int(y_act[i])) for i in order]
        res["bedroc_20"] = round(float(CalcBEDROC(ranked, 1, 20.0)), 4)
        efs = CalcEnrichment(ranked, 1, [0.05, 0.10])
        res["ef_5pct"] = round(float(efs[0]), 3)
        res["ef_10pct"] = round(float(efs[1]), 3)
    return res

SCORE_COLS = [
    "vina_4D44", "vina_4ALK", "vina_4CV1", "vina_6YUR", "vina_4ALI", "vina_4CV0",
    "ensemble_min_kcal_mol", "ensemble_mean_kcal_mol", "ensemble_boltzmann_kcal_mol",
    "ensemble_harmonic_rank", "nadp_mean_kcal_mol", "nadph_mean_kcal_mol"
]

holo_134_metrics = {c: eval_col(df_holo_134, c) for c in SCORE_COLS}
apo_134_metrics = {c: eval_col(df_apo_134, c) for c in SCORE_COLS}
holo_184_ic50 = {c: eval_col(df_holo_184, c) for c in SCORE_COLS}

# 5-fold Bemis-Murcko scaffold-split CV on 134 exact-MIC compounds
scaf_counts = df_holo_134.groupby("bemis_murcko_scaffold").size().sort_values(ascending=False)
folds = [[] for _ in range(5)]
fold_sizes = [0] * 5
for scaf, cnt in scaf_counts.items():
    k = int(np.argmin(fold_sizes))
    folds[k].append(scaf)
    fold_sizes[k] += cnt

scaf_cv_holo = {}
scaf_cv_apo = {}
for name, dfe, out_dict in [("holo", df_holo_134, scaf_cv_holo), ("apo", df_apo_134, scaf_cv_apo)]:
    for col in ["vina_4CV0", "vina_4ALI", "ensemble_mean_kcal_mol", "ensemble_boltzmann_kcal_mol", "ensemble_harmonic_rank"]:
        r_ic, r_mic, bds, aucs, ef10s = [], [], [], [], []
        for k in range(5):
            sub = dfe[dfe["bemis_murcko_scaffold"].isin(folds[k])]
            s = -sub[col].values.astype(float)
            r_ic.append(float(spearmanr(s, sub["median_pIC50_Ki"]).statistic))
            r_mic.append(float(spearmanr(s, sub["median_pMIC_all"]).statistic))
            y_act = sub["is_active"].values.astype(int)
            aucs.append(float(roc_auc_score(y_act, s)))
            order = np.argsort(-s)
            ranked = [(float(s[i]), int(y_act[i])) for i in order]
            bds.append(float(CalcBEDROC(ranked, 1, 20.0)))
            ef10s.append(float(CalcEnrichment(ranked, 1, [0.10])[0]))
        out_dict[col] = {
            "rho_pIC50_mean": round(float(np.mean(r_ic)), 4), "rho_pIC50_sd": round(float(np.std(r_ic)), 4),
            "rho_pMIC_mean": round(float(np.mean(r_mic)), 4), "rho_pMIC_sd": round(float(np.std(r_mic)), 4),
            "roc_auc_mean": round(float(np.mean(aucs)), 4), "roc_auc_sd": round(float(np.std(aucs)), 4),
            "bedroc20_mean": round(float(np.mean(bds)), 4), "bedroc20_sd": round(float(np.std(bds)), 4),
            "ef10_mean": round(float(np.mean(ef10s)), 3), "ef10_sd": round(float(np.std(ef10s)), 3),
        }

# Paired Apo vs. Holo statistical ablation
ablation = {}
for col in SCORE_COLS:
    w_score = wilcoxon(df_holo_134[col].values, df_apo_134[col].values)
    r_h = df_holo_134[col].rank(ascending=True).values
    r_a = df_apo_134[col].rank(ascending=True).values
    w_rank = wilcoxon(r_h, r_a)
    ablation[col] = {
        "holo_median": round(float(np.median(df_holo_134[col].values)), 3),
        "apo_median": round(float(np.median(df_apo_134[col].values)), 3),
        "median_diff_holo_minus_apo": round(float(np.median(df_holo_134[col].values - df_apo_134[col].values)), 3),
        "wilcoxon_score_p": float(f"{w_score.pvalue:.3e}"),
        "wilcoxon_rank_p": float(f"{w_rank.pvalue:.3e}"),
        "delta_rho_pIC50": paired_boot_delta_rho(-df_holo_134[col].values, -df_apo_134[col].values, df_holo_134["median_pIC50_Ki"].values),
        "delta_rho_pMIC": paired_boot_delta_rho(-df_holo_134[col].values, -df_apo_134[col].values, df_holo_134["median_pMIC_all"].values),
    }

# Contact & steric clash rates across all 1,134 poses (and on best-PDB poses for 189 compounds)
def pose_qc_summary(poses_df):
    n = len(poses_df)
    return {
        "n_poses": int(n),
        "tyr157_le_4A_pct": round(100.0 * float((poses_df["d_tyr157_A"] <= 4.0).mean()), 2),
        "cofactor_le_4A_pct": round(100.0 * float((poses_df["d_cofactor_A"] <= 4.0).mean()), 2),
        "nicotinamide_le_4p5A_pct": round(100.0 * float((poses_df["d_nicotinamide_A"] <= 4.5).mean()), 2),
        "cofactor_steric_overlap_lt_2A_pct": round(100.0 * float((poses_df["d_cofactor_A"] < 2.0).mean()), 2),
        "steric_clash_dg_gt_0_pct": round(100.0 * float((poses_df["vina_aff"] > 0.0).mean()), 2),
        "steric_clash_dg_gt_0_n": int((poses_df["vina_aff"] > 0.0).sum()),
        "median_d_tyr157_A": round(float(poses_df["d_tyr157_A"].median()), 3),
        "median_d_cofactor_A": round(float(poses_df["d_cofactor_A"].median()), 3),
        "median_d_nicotinamide_A": round(float(poses_df["d_nicotinamide_A"].median()), 3),
        "median_vina_kcal_mol": round(float(poses_df["vina_aff"].median()), 3),
    }

contact_ablation = {
    "holo_all_1134_poses": pose_qc_summary(holo_poses),
    "apo_all_1134_poses": pose_qc_summary(apo_poses),
    "holo_134_exact_mic_poses": pose_qc_summary(holo_poses[holo_poses["ligand_id"].isin(df_holo_134["molecule_chembl_id"])]),
    "apo_134_exact_mic_poses": pose_qc_summary(apo_poses[apo_poses["ligand_id"].isin(df_apo_134["molecule_chembl_id"])]),
}

# NADP+ vs NADPH holo state comparison on 134 exact-MIC
nadp_vs_nadph_holo = {
    "nadp_mean_metrics": holo_134_metrics["nadp_mean_kcal_mol"],
    "nadph_mean_metrics": holo_134_metrics["nadph_mean_kcal_mol"],
    "delta_rho_pIC50_nadp_minus_nadph": paired_boot_delta_rho(-df_holo_134["nadp_mean_kcal_mol"].values, -df_holo_134["nadph_mean_kcal_mol"].values, df_holo_134["median_pIC50_Ki"].values),
    "delta_rho_pMIC_nadp_minus_nadph": paired_boot_delta_rho(-df_holo_134["nadp_mean_kcal_mol"].values, -df_holo_134["nadph_mean_kcal_mol"].values, df_holo_134["median_pMIC_all"].values),
    "wilcoxon_nadp_vs_nadph_p": float(f"{wilcoxon(df_holo_134['nadp_mean_kcal_mol'].values, df_holo_134['nadph_mean_kcal_mol'].values).pvalue:.3e}"),
}

# External 5 ACS Omega 2026 compounds (holo vs apo)
ext_holo = holo[holo["dataset"] == "ACS_Omega_2026_ext"].copy()
ext_apo = apo[apo["dataset"] == "ACS_Omega_2026_ext"].copy()
ext_summary = []
for _, rh in ext_holo.iterrows():
    lid = rh["ligand_id"]
    ra = ext_apo[ext_apo["ligand_id"] == lid].iloc[0]
    row = {
        "ligand_id": lid,
        "ligand_name": rh["ligand_name"],
        "holo_per_pdb": {p: float(rh[f"vina_{p}"]) for p in PDBS},
        "apo_per_pdb": {p: float(ra[f"vina_{p}"]) for p in PDBS},
        "holo_boltzmann": float(rh["ensemble_boltzmann_kcal_mol"]),
        "apo_boltzmann": float(ra["ensemble_boltzmann_kcal_mol"]),
        "holo_mean": float(rh["ensemble_mean_kcal_mol"]),
        "apo_mean": float(ra["ensemble_mean_kcal_mol"]),
        "holo_rank_4CV0_of_189": int(rh["rank_4CV0"]),
        "apo_rank_4CV0_of_189": int(ra["rank_4CV0"]),
        "holo_rank_boltzmann_of_189": int(rh["rank_ensemble_boltzmann"]),
        "apo_rank_boltzmann_of_189": int(ra["rank_ensemble_boltzmann"]),
        "holo_rank_mean_of_189": int(rh["rank_ensemble_mean"]),
        "apo_rank_mean_of_189": int(ra["rank_ensemble_mean"]),
        "holo_rank_harmonic_of_189": int(rh["rank_ensemble_harmonic"]),
        "holo_best_pdb": str(rh["best_pdb"]),
        "holo_best_d_tyr157_OH_A": float(rh["best_pose_d_tyr157_OH_A"]),
        "holo_best_d_cofactor_A": float(rh["best_pose_d_cofactor_A"]),
        "holo_best_d_nicotinamide_A": float(rh["best_pose_d_nicotinamide_A"]),
        "holo_n_pdbs_steric_clash_dg_gt0": int(rh["n_pdbs_steric_clash_dg_gt0"]),
    }
    ext_summary.append(row)

out = {
    "n_exact_mic": 134,
    "n_actives_mic_le_8": int(df_holo_134["is_active"].sum()),
    "n_all_paired": 184,
    "fold_sizes_scaffold_5fold": fold_sizes,
    "holo_134_metrics": holo_134_metrics,
    "apo_134_metrics": apo_134_metrics,
    "holo_184_pIC50_metrics": holo_184_ic50,
    "scaffold_5fold_holo": scaf_cv_holo,
    "scaffold_5fold_apo": scaf_cv_apo,
    "apo_vs_holo_ablation": ablation,
    "contact_and_clash_ablation": contact_ablation,
    "nadp_vs_nadph_holo": nadp_vs_nadph_holo,
    "external_acs_omega_5": ext_summary,
}

with open(f"{HOLO_DIR}/gate1_holo_vs_apo_stats.json", "w") as f:
    json.dump(out, f, indent=2)

print("=== COFACTOR-RETAINED (R+) (n=134 exact MIC, 94 actives) ===")
for c in ["vina_4CV0", "vina_4ALI", "vina_4D44", "vina_4ALK", "vina_4CV1", "vina_6YUR", "ensemble_boltzmann_kcal_mol", "ensemble_mean_kcal_mol", "ensemble_harmonic_rank", "nadp_mean_kcal_mol", "nadph_mean_kcal_mol"]:
    m = holo_134_metrics[c]
    a = ablation[c]
    print(f"{c:28s} | rho_IC50={m['spearman_pIC50']['stat']:+.4f} {m['spearman_pIC50']['ci95']} (Δ={a['delta_rho_pIC50']['delta_rho']:+.4f}, p={a['delta_rho_pIC50']['p_boot_2sided']}) | rho_MIC={m['spearman_pMIC']['stat']:+.4f} {m['spearman_pMIC']['ci95']} (Δ={a['delta_rho_pMIC']['delta_rho']:+.4f}, p={a['delta_rho_pMIC']['p_boot_2sided']}) | AUC={m['roc_auc']:.4f} | BEDROC20={m['bedroc_20']:.4f} | EF10={m['ef_10pct']:.2f}")

print("\n=== CONTACT & CLASH ABLATION (All 1,134 poses) ===")
print("HOLO:", contact_ablation["holo_all_1134_poses"])
print("APO :", contact_ablation["apo_all_1134_poses"])

print("\n=== EXTERNAL ACS OMEGA 2026 (HOLO vs APO, rank/189) ===")
for r in ext_summary:
    print(f"{r['ligand_id']:15s} ({r['ligand_name']:18s}): 4CV0={r['holo_per_pdb']['4CV0']:+6.2f} (apo {r['apo_per_pdb']['4CV0']:+6.2f}) | Boltz={r['holo_boltzmann']:+6.2f} (rk {r['holo_rank_boltzmann_of_189']:3d}; apo {r['apo_boltzmann']:+6.2f} rk {r['apo_rank_boltzmann_of_189']:3d}) | Mean={r['holo_mean']:+6.2f} (rk {r['holo_rank_mean_of_189']:3d}) | Tyr={r['holo_best_d_tyr157_OH_A']:.2f}Å Cof={r['holo_best_d_cofactor_A']:.2f}Å Nic={r['holo_best_d_nicotinamide_A']:.2f}Å Clashes={r['holo_n_pdbs_steric_clash_dg_gt0']}/6")
