import os
import json
import warnings
import numpy as np
import pandas as pd
from scipy.stats import spearmanr, pearsonr
from sklearn.model_selection import GroupKFold
from sklearn.pipeline import Pipeline
from sklearn.impute import SimpleImputer
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import RidgeCV, ElasticNetCV
from sklearn.ensemble import RandomForestRegressor, ExtraTreesRegressor, HistGradientBoostingRegressor
from sklearn.metrics import r2_score, root_mean_squared_error, mean_absolute_error, roc_auc_score
from sklearn.inspection import permutation_importance
from rdkit import Chem, DataStructs
from rdkit.Chem import rdFingerprintGenerator
from rdkit.ML.Scoring.Scoring import CalcBEDROC

warnings.filterwarnings("ignore")

BASE = "/workspace/abr-fabi-q1"
OUT_DIR = f"{BASE}/gate2_abr"
os.makedirs(OUT_DIR, exist_ok=True)

df_134 = pd.read_csv(f"{OUT_DIR}/gate2_chembl134_abr_features.csv")
df_ext5 = pd.read_csv(f"{OUT_DIR}/gate2_external5_abr_features.csv")
assert len(df_134) == 134, f"Expected 134, got {len(df_134)}"
assert len(df_ext5) == 5, f"Expected 5, got {len(df_ext5)}"

# Explicit molar unit verification
mic_uM = (df_134["median_MIC_ug_mL_all"] / df_134["mw"]) * 1000.0
pmic_calc = -np.log10(mic_uM * 1e-6)
max_pmic_diff = float(np.max(np.abs(pmic_calc - df_134["median_pMIC_all"])))
df_134["pMIC"] = pmic_calc
df_134["pIC50"] = df_134["median_pIC50_Ki"]
df_134["delta_pActivity"] = df_134["pMIC"] - df_134["pIC50"]
df_134["is_active"] = (df_134["median_MIC_ug_mL_all"] <= 8.0).astype(int)

print(f"Verified n={len(df_134)}, actives (MIC<=8 ug/mL)={int(df_134['is_active'].sum())}, max |pMIC_calc - median_pMIC_all|={max_pmic_diff:.6f}")

# Nested feature sets
FEAT_A = ["vina_4CV0"]
FEAT_B = [
    "vina_4D44", "vina_4ALK", "vina_4CV1", "vina_6YUR", "vina_4ALI", "vina_4CV0",
    "ensemble_boltzmann_kcal_mol", "ensemble_mean_kcal_mol",
    "cofactor_pref_nadp_minus_nadph", "best_pose_d_tyr157_OH_A",
    "best_pose_d_cofactor_A", "best_pose_d_nicotinamide_A", "n_pdbs_steric_clash_dg_gt0",
]
FEAT_C = [
    "MW", "cLogP", "TPSA", "HBD", "HBA", "RotBonds", "Fsp3", "QED", "BertzCT", "LabuteASA",
    "NPR1", "NPR2", "Globularity", "PBF", "RotBondFrac", "AromaticRings",
    "est_charge_pH74", "is_acidic", "is_basic", "is_zwitterionic", "is_neutral",
    "cLogP_over_TPSA", "amphiphilic_proxy",
]
FEAT_D = FEAT_B + FEAT_C

FEATURE_SETS = {
    "Model_A_SinglePDB_4CV0": FEAT_A,
    "Model_B_Holo_Ensemble": FEAT_B,
    "Model_C_Access_Retention": FEAT_C,
    "Model_D_Full_ABR": FEAT_D,
}

# Strict 5-fold Bemis-Murcko scaffold-grouped CV via GroupKFold
groups = df_134["bemis_murcko_scaffold"].fillna("NO_SCAFFOLD").astype(str).values
gkf = GroupKFold(n_splits=5)
splits = list(gkf.split(df_134, df_134["pMIC"].values, groups=groups))
fold_ids = np.zeros(len(df_134), dtype=int)
fold_sizes = []
for k, (tr_idx, te_idx) in enumerate(splits):
    fold_ids[te_idx] = k
    fold_sizes.append(int(len(te_idx)))
    assert len(set(groups[tr_idx]) & set(groups[te_idx])) == 0, f"Scaffold leakage in fold {k}"
print(f"GroupKFold(5) verified zero scaffold leakage: fold_sizes={fold_sizes}, unique_scaffolds={len(set(groups))}")

def make_estimators():
    return {
        "Ridge": Pipeline([
            ("imp", SimpleImputer(strategy="median")),
            ("sc", StandardScaler()),
            ("reg", RidgeCV(alphas=np.logspace(-2, 4, 49))),
        ]),
        "ElasticNet": Pipeline([
            ("imp", SimpleImputer(strategy="median")),
            ("sc", StandardScaler()),
            ("reg", ElasticNetCV(l1_ratio=[0.1, 0.3, 0.5, 0.7, 0.9], alphas=np.logspace(-3, 2, 25), cv=4, random_state=42, max_iter=5000)),
        ]),
        "RandomForest": Pipeline([
            ("imp", SimpleImputer(strategy="median")),
            ("reg", RandomForestRegressor(n_estimators=400, max_depth=8, min_samples_leaf=3, random_state=42, n_jobs=1)),
        ]),
        "ExtraTrees": Pipeline([
            ("imp", SimpleImputer(strategy="median")),
            ("reg", ExtraTreesRegressor(n_estimators=400, max_depth=10, min_samples_leaf=2, random_state=42, n_jobs=1)),
        ]),
        "HistGBR": Pipeline([
            ("imp", SimpleImputer(strategy="median")),
            ("reg", HistGradientBoostingRegressor(max_depth=4, max_iter=150, learning_rate=0.05, min_samples_leaf=8, random_state=42)),
        ]),
    }

def eval_oof(y_true, y_pred, y_active, n_boot=1000):
    rng = np.random.default_rng(42)
    n = len(y_true)
    rho, rho_p = spearmanr(y_pred, y_true)
    r, r_p = pearsonr(y_pred, y_true)
    r2 = r2_score(y_true, y_pred)
    rmse = root_mean_squared_error(y_true, y_pred)
    mae = mean_absolute_error(y_true, y_pred)
    auc = roc_auc_score(y_active, y_pred)
    order = np.argsort(-y_pred)
    ranked = [(float(y_pred[i]), int(y_active[i])) for i in order]
    bedroc20 = float(CalcBEDROC(ranked, 1, 20.0))

    idx = rng.integers(0, n, size=(n_boot, n))
    b_rho, b_r, b_r2, b_rmse, b_mae, b_auc = [], [], [], [], [], []
    for b in idx:
        yt, yp, ya = y_true[b], y_pred[b], y_active[b]
        rr, _ = spearmanr(yp, yt)
        pp, _ = pearsonr(yp, yt)
        if np.isfinite(rr): b_rho.append(rr)
        if np.isfinite(pp): b_r.append(pp)
        b_r2.append(r2_score(yt, yp))
        b_rmse.append(root_mean_squared_error(yt, yp))
        b_mae.append(mean_absolute_error(yt, yp))
        if len(np.unique(ya)) == 2:
            b_auc.append(roc_auc_score(ya, yp))

    return {
        "spearman_rho": round(float(rho), 4),
        "spearman_p": float(f"{rho_p:.3e}"),
        "spearman_ci95": [round(float(np.percentile(b_rho, 2.5)), 4), round(float(np.percentile(b_rho, 97.5)), 4)],
        "pearson_r": round(float(r), 4),
        "pearson_p": float(f"{r_p:.3e}"),
        "pearson_ci95": [round(float(np.percentile(b_r, 2.5)), 4), round(float(np.percentile(b_r, 97.5)), 4)],
        "r2": round(float(r2), 4),
        "r2_ci95": [round(float(np.percentile(b_r2, 2.5)), 4), round(float(np.percentile(b_r2, 97.5)), 4)],
        "rmse": round(float(rmse), 4),
        "rmse_ci95": [round(float(np.percentile(b_rmse, 2.5)), 4), round(float(np.percentile(b_rmse, 97.5)), 4)],
        "mae": round(float(mae), 4),
        "mae_ci95": [round(float(np.percentile(b_mae, 2.5)), 4), round(float(np.percentile(b_mae, 97.5)), 4)],
        "roc_auc": round(float(auc), 4),
        "roc_auc_ci95": [round(float(np.percentile(b_auc, 2.5)), 4), round(float(np.percentile(b_auc, 97.5)), 4)],
        "bedroc_20": round(float(bedroc20), 4),
    }

def paired_boot_delta_rho(pred_new, pred_base, y_true, n_boot=1000):
    rng = np.random.default_rng(42)
    n = len(y_true)
    r_new, _ = spearmanr(pred_new, y_true)
    r_base, _ = spearmanr(pred_base, y_true)
    obs = float(r_new - r_base)
    idx = rng.integers(0, n, size=(n_boot, n))
    diffs = []
    for b in idx:
        rn, _ = spearmanr(pred_new[b], y_true[b])
        rb, _ = spearmanr(pred_base[b], y_true[b])
        if np.isfinite(rn) and np.isfinite(rb):
            diffs.append(rn - rb)
    diffs = np.array(diffs)
    lo, hi = np.percentile(diffs, [2.5, 97.5])
    p_two = min(1.0, max(1.0 / n_boot, float(2.0 * min(np.mean(diffs <= 0), np.mean(diffs >= 0)))))
    return {
        "delta_rho": round(obs, 4),
        "ci95": [round(float(lo), 4), round(float(hi), 4)],
        "p_boot_2sided": round(p_two, 4),
    }

all_results = {
    "n_exact_mic": len(df_134),
    "n_actives_mic_le_8": int(df_134["is_active"].sum()),
    "unique_bemis_murcko_scaffolds": len(set(groups)),
    "fold_sizes": fold_sizes,
    "unit_check_max_pmic_diff": round(max_pmic_diff, 6),
    "targets": {},
    "best_per_model_summary": {},
    "pairwise_ModelD_comparisons": {},
}

oof_store = pd.DataFrame({
    "molecule_chembl_id": df_134["molecule_chembl_id"],
    "bemis_murcko_scaffold": df_134["bemis_murcko_scaffold"],
    "strain_classes": df_134["strain_classes"],
    "fold": fold_ids,
    "pIC50": np.round(df_134["pIC50"], 4),
    "pMIC": np.round(df_134["pMIC"], 4),
    "median_MIC_ug_mL_all": df_134["median_MIC_ug_mL_all"],
    "delta_pActivity": np.round(df_134["delta_pActivity"], 4),
    "is_active": df_134["is_active"],
})

for target_name in ["pMIC", "delta_pActivity"]:
    y = df_134[target_name].values.astype(float)
    y_act = df_134["is_active"].values.astype(int) if target_name == "pMIC" else (df_134["delta_pActivity"].values >= -1.5).astype(int)
    target_res = {}
    oof_map = {}

    for mname, cols in FEATURE_SETS.items():
        X = df_134[cols].values.astype(float)
        target_res[mname] = {}
        for ename in make_estimators().keys():
            oof = np.zeros(len(df_134), dtype=float)
            for k, (tr_idx, te_idx) in enumerate(splits):
                est = make_estimators()[ename]
                est.fit(X[tr_idx], y[tr_idx])
                oof[te_idx] = est.predict(X[te_idx])
            metrics = eval_oof(y, oof, y_act, n_boot=1000)
            target_res[mname][ename] = metrics
            oof_map[(mname, ename)] = oof
            oof_store[f"oof_{target_name}_{mname}_{ename}"] = np.round(oof, 4)

    # Identify best overall and best linear estimator for each model on OOF Spearman rho
    best_summary = {}
    for mname in FEATURE_SETS:
        best_any = max(target_res[mname].items(), key=lambda kv: kv[1]["spearman_rho"])
        best_lin = max([(k, v) for k, v in target_res[mname].items() if k in ("Ridge", "ElasticNet")], key=lambda kv: kv[1]["spearman_rho"])
        best_summary[mname] = {
            "best_overall_estimator": best_any[0],
            "best_overall": best_any[1],
            "best_linear_estimator": best_lin[0],
            "best_linear": best_lin[1],
        }
    all_results["targets"][target_name] = target_res
    all_results["best_per_model_summary"][target_name] = best_summary

    # Paired bootstrap Δρ comparing Model D (best overall) vs Model A, B, C (each at its best overall) and vs raw -vina_4CV0
    d_est = best_summary["Model_D_Full_ABR"]["best_overall_estimator"]
    d_pred = oof_map[("Model_D_Full_ABR", d_est)]
    raw_4cv0 = -df_134["vina_4CV0"].values.astype(float)
    pw = {
        "ModelD_estimator": d_est,
        "ModelD_vs_raw_4CV0": paired_boot_delta_rho(d_pred, raw_4cv0, y, n_boot=1000),
    }
    for base_m in ["Model_A_SinglePDB_4CV0", "Model_B_Holo_Ensemble", "Model_C_Access_Retention"]:
        b_est = best_summary[base_m]["best_overall_estimator"]
        pw[f"ModelD_vs_{base_m}_({b_est})"] = paired_boot_delta_rho(d_pred, oof_map[(base_m, b_est)], y, n_boot=1000)
        # Also same-estimator comparison using Ridge
        pw[f"ModelD_Ridge_vs_{base_m}_Ridge"] = paired_boot_delta_rho(
            oof_map[("Model_D_Full_ABR", "Ridge")], oof_map[(base_m, "Ridge")], y, n_boot=1000
        )
    all_results["pairwise_ModelD_comparisons"][target_name] = pw

# Out-of-fold permutation feature importance (5 folds x 25 repeats, n_jobs=1 so fast!)
perm_rows = []
perm_dict = {}
for target_name in ["pMIC", "delta_pActivity"]:
    y = df_134[target_name].values.astype(float)
    X = df_134[FEAT_D].values.astype(float)
    best_e = all_results["best_per_model_summary"][target_name]["Model_D_Full_ABR"]["best_overall_estimator"]
    eval_ests = list(dict.fromkeys([best_e, "Ridge", "ExtraTrees"]))
    perm_dict[target_name] = {}
    for ename in eval_ests:
        fold_imps = []
        for k, (tr_idx, te_idx) in enumerate(splits):
            m = make_estimators()[ename]
            m.fit(X[tr_idx], y[tr_idx])
            pi = permutation_importance(m, X[te_idx], y[te_idx], n_repeats=25, random_state=42 + k, scoring="neg_root_mean_squared_error", n_jobs=1)
            fold_imps.append(pi.importances_mean)
        mean_imp = np.mean(fold_imps, axis=0)
        sd_imp = np.std(fold_imps, axis=0)
        order = np.argsort(-mean_imp)
        perm_dict[target_name][ename] = [
            {"feature": FEAT_D[i], "imp_rmse_mean": round(float(mean_imp[i]), 5), "imp_rmse_sd": round(float(sd_imp[i]), 5)}
            for i in order[:15]
        ]
        for rank_i, idx_f in enumerate(order, 1):
            perm_rows.append({
                "target": target_name,
                "estimator": ename,
                "rank": rank_i,
                "feature": FEAT_D[idx_f],
                "feature_group": "Binding_Holo" if FEAT_D[idx_f] in FEAT_B else "Access_Retention",
                "imp_rmse_mean": round(float(mean_imp[idx_f]), 5),
                "imp_rmse_sd": round(float(sd_imp[idx_f]), 5),
            })

all_results["permutation_importance_ModelD"] = perm_dict
pd.DataFrame(perm_rows).to_csv(f"{OUT_DIR}/gate2_feature_importance.csv", index=False)

# Univariate correlations
uni_rows = []
for f in FEAT_D:
    vals = df_134[f].values.astype(float)
    if np.nanstd(vals) == 0:
        continue
    r_mic, p_mic = spearmanr(vals, df_134["pMIC"].values)
    r_ic, p_ic = spearmanr(vals, df_134["pIC50"].values)
    r_gap, p_gap = spearmanr(vals, df_134["delta_pActivity"].values)
    uni_rows.append({
        "feature": f,
        "group": "Binding_Holo" if f in FEAT_B else "Access_Retention",
        "rho_pMIC": round(float(r_mic), 4), "p_pMIC": float(f"{p_mic:.3e}"),
        "rho_pIC50": round(float(r_ic), 4), "p_pIC50": float(f"{p_ic:.3e}"),
        "rho_delta_pActivity": round(float(r_gap), 4), "p_delta_pActivity": float(f"{p_gap:.3e}"),
    })
df_uni = pd.DataFrame(uni_rows).sort_values("rho_delta_pActivity", key=np.abs, ascending=False)
df_uni.to_csv(f"{OUT_DIR}/gate2_univariate_correlations.csv", index=False)
all_results["top_univariate_delta_pActivity"] = df_uni.head(12).to_dict(orient="records")

# 3 Potent enzyme failures diagnosis
FAIL_IDS = ["CHEMBL3322721", "CHEMBL4204517", "CHEMBL5527839"]
best_pmic_e = all_results["best_per_model_summary"]["pMIC"]["Model_D_Full_ABR"]["best_overall_estimator"]
best_gap_e = all_results["best_per_model_summary"]["delta_pActivity"]["Model_D_Full_ABR"]["best_overall_estimator"]
fail_diag = []
for cid in FAIL_IDS:
    r = df_134[df_134["molecule_chembl_id"] == cid].iloc[0]
    oof_r = oof_store[oof_store["molecule_chembl_id"] == cid].iloc[0]
    fail_diag.append({
        "molecule_chembl_id": cid,
        "pIC50": round(float(r["pIC50"]), 3),
        "pMIC": round(float(r["pMIC"]), 3),
        "MIC_ug_mL": float(r["median_MIC_ug_mL_all"]),
        "delta_pActivity": round(float(r["delta_pActivity"]), 3),
        "oof_pred_pMIC_ModelD_best": float(oof_r[f"oof_pMIC_Model_D_Full_ABR_{best_pmic_e}"]),
        "oof_pred_pMIC_ModelD_Ridge": float(oof_r["oof_pMIC_Model_D_Full_ABR_Ridge"]),
        "oof_pred_gap_ModelD_best": float(oof_r[f"oof_delta_pActivity_Model_D_Full_ABR_{best_gap_e}"]),
        "holo_boltzmann": float(r["ensemble_boltzmann_kcal_mol"]),
        "holo_4CV0": float(r["vina_4CV0"]),
        "MW": float(r["MW"]),
        "cLogP": float(r["cLogP"]),
        "TPSA": float(r["TPSA"]),
        "HBD": int(r["HBD"]),
        "HBA": int(r["HBA"]),
        "RotBonds": int(r["RotBonds"]),
        "Fsp3": float(r["Fsp3"]),
        "Globularity": float(r["Globularity"]),
        "PBF": float(r["PBF"]),
        "est_charge_pH74": int(r["est_charge_pH74"]),
        "QED": float(r["QED"]),
    })
all_results["potent_enzyme_failures_diagnosis"] = fail_diag

# Final full-134 models & external 5 ACS Omega predictions + ECFP4 Tmax
mfpgen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
fps_134 = [mfpgen.GetFingerprint(Chem.MolFromSmiles(s)) for s in df_134["canonical_smiles"]]
ids_134 = df_134["molecule_chembl_id"].tolist()

X_tr_D = df_134[FEAT_D].values.astype(float)
X_ext_D = df_ext5[FEAT_D].values.astype(float)

final_models = {}
for target_name in ["pMIC", "delta_pActivity"]:
    y_tr = df_134[target_name].values.astype(float)
    final_models[target_name] = {}
    for ename in ["Ridge", "RandomForest", "ExtraTrees", "HistGBR"]:
        m = make_estimators()[ename]
        m.fit(X_tr_D, y_tr)
        final_models[target_name][ename] = m

ext_preds = []
for idx, r in df_ext5.iterrows():
    fp = mfpgen.GetFingerprint(Chem.MolFromSmiles(r["canonical_smiles"]))
    sims = DataStructs.BulkTanimotoSimilarity(fp, fps_134)
    best_i = int(np.argmax(sims))
    tmax = round(float(sims[best_i]), 4)
    nn_id = ids_134[best_i]

    x_row = X_ext_D[idx:idx+1]
    pred_pmic_best = float(final_models["pMIC"][best_pmic_e].predict(x_row)[0])
    pred_pmic_et = float(final_models["pMIC"]["ExtraTrees"].predict(x_row)[0])
    pred_pmic_rf = float(final_models["pMIC"]["RandomForest"].predict(x_row)[0])
    pred_pmic_ridge = float(final_models["pMIC"]["Ridge"].predict(x_row)[0])
    pred_gap_best = float(final_models["delta_pActivity"][best_gap_e].predict(x_row)[0])
    pred_gap_ridge = float(final_models["delta_pActivity"]["Ridge"].predict(x_row)[0])

    ext_preds.append({
        "compound_id": r["compound_id"],
        "compound_name": r["compound_name"],
        "pubchem_cid": int(r["pubchem_cid"]) if pd.notna(r["pubchem_cid"]) else None,
        "obs_atcc29213_pMIC": float(r["atcc29213_pMIC"]),
        "obs_23MR_pMIC": float(r["s23mr_pMIC"]),
        "obs_atcc29213_MIC_ug_mL": float(r["atcc29213_MIC_ug_mL"]),
        "obs_23MR_MIC_ug_mL": float(r["s23mr_MIC_ug_mL"]),
        "best_pMIC_estimator": best_pmic_e,
        "pred_pMIC_ABR_best": round(pred_pmic_best, 3),
        "pred_pMIC_ABR_ExtraTrees": round(pred_pmic_et, 3),
        "pred_pMIC_ABR_RF": round(pred_pmic_rf, 3),
        "pred_pMIC_ABR_Ridge": round(pred_pmic_ridge, 3),
        "pred_delta_pActivity_best": round(pred_gap_best, 3),
        "pred_delta_pActivity_Ridge": round(pred_gap_ridge, 3),
        "ecfp4_Tmax_to_134": tmax,
        "ecfp4_NN_in_134": nn_id,
        "in_applicability_domain_Tmax_ge_0p30": bool(tmax >= 0.30),
        "holo_4CV0_kcal_mol": float(r["vina_4CV0"]),
        "holo_boltzmann_kcal_mol": float(r["ensemble_boltzmann_kcal_mol"]),
        "holo_mean_kcal_mol": float(r["ensemble_mean_kcal_mol"]),
        "holo_rank_4CV0_of_189": int(r["rank_4CV0"]),
        "holo_rank_boltzmann_of_189": int(r["rank_ensemble_boltzmann"]),
        "holo_rank_mean_of_189": int(r["rank_ensemble_mean"]),
        "holo_best_d_tyr157_OH_A": float(r["best_pose_d_tyr157_OH_A"]),
        "holo_best_d_cofactor_A": float(r["best_pose_d_cofactor_A"]),
        "holo_n_clashes_of_6": int(r["n_pdbs_steric_clash_dg_gt0"]),
        "MW": float(r["MW"]),
        "cLogP": float(r["cLogP"]),
        "TPSA": float(r["TPSA"]),
        "Fsp3": float(r["Fsp3"]),
        "Globularity": float(r["Globularity"]),
        "PBF": float(r["PBF"]),
        "est_charge_pH74": int(r["est_charge_pH74"]),
    })

all_results["external_acs_omega_5_abr_predictions"] = ext_preds

pd.DataFrame(ext_preds).to_csv(f"{OUT_DIR}/gate2_external5_predictions.csv", index=False)
oof_store.to_csv(f"{OUT_DIR}/gate2_oof_predictions.csv", index=False)
with open(f"{OUT_DIR}/gate2_abr_results.json", "w") as f:
    json.dump(all_results, f, indent=2)

print("\n=== GATE 2 SUMMARY (5-FOLD BEMIS-MURCKO GroupKFold, n=134) ===")
for tname in ["pMIC", "delta_pActivity"]:
    print(f"\n--- Target: {tname} ---")
    for mname in FEATURE_SETS:
        bs = all_results["best_per_model_summary"][tname][mname]
        bo = bs["best_overall"]
        bl = bs["best_linear"]
        print(f"  {mname:26s} BEST[{bs['best_overall_estimator']:12s}]: rho={bo['spearman_rho']:+.4f} {bo['spearman_ci95']} | r={bo['pearson_r']:+.4f} | R2={bo['r2']:+.4f} | RMSE={bo['rmse']:.4f} | MAE={bo['mae']:.4f} | AUC={bo['roc_auc']:.4f} | BEDROC20={bo['bedroc_20']:.4f}")
        if bs["best_linear_estimator"] != bs["best_overall_estimator"]:
            print(f"  {mname:26s}  LIN[{bs['best_linear_estimator']:12s}]: rho={bl['spearman_rho']:+.4f} {bl['spearman_ci95']} | r={bl['pearson_r']:+.4f} | R2={bl['r2']:+.4f} | RMSE={bl['rmse']:.4f} | MAE={bl['mae']:.4f} | AUC={bl['roc_auc']:.4f} | BEDROC20={bl['bedroc_20']:.4f}")
    print("  Pairwise Model D comparisons:")
    for k, v in all_results["pairwise_ModelD_comparisons"][tname].items():
        if isinstance(v, dict):
            print(f"    {k:52s}: delta_rho={v['delta_rho']:+.4f} {v['ci95']} p={v['p_boot_2sided']}")

print("\n=== TOP 8 PERMUTATION IMPORTANCE (Model D best) ===")
for tname in ["pMIC", "delta_pActivity"]:
    be = all_results["best_per_model_summary"][tname]["Model_D_Full_ABR"]["best_overall_estimator"]
    print(f"  {tname} ({be}):", [(x["feature"], x["imp_rmse_mean"], x["imp_rmse_sd"]) for x in perm_dict[tname][be][:8]])

print("\n=== 3 POTENT ENZYME FAILURES ===")
for fd in fail_diag:
    print(f"  {fd['molecule_chembl_id']}: pIC50={fd['pIC50']}, pMIC={fd['pMIC']} (MIC={fd['MIC_ug_mL']} ug/mL), gap={fd['delta_pActivity']}, OOF_pred_pMIC={fd['oof_pred_pMIC_ModelD_best']}, MW={fd['MW']}, cLogP={fd['cLogP']}, TPSA={fd['TPSA']}, HBD={fd['HBD']}")

print("\n=== EXTERNAL 5 ACS OMEGA PREDICTIONS ===")
for r in ext_preds:
    print(f"  {r['compound_id']:15s} ({r['compound_name']:18s}): obs_pMIC={r['obs_atcc29213_pMIC']:.2f} (23MR={r['obs_23MR_pMIC']:.2f}) | pred_best={r['pred_pMIC_ABR_best']:.2f} (ET={r['pred_pMIC_ABR_ExtraTrees']:.2f}, Ridge={r['pred_pMIC_ABR_Ridge']:.2f}) | Tmax={r['ecfp4_Tmax_to_134']:.3f} | Clashes={r['holo_n_clashes_of_6']}/6")
