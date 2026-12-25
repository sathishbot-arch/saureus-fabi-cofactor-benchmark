import os
import json
import math
import warnings
import numpy as np
import pandas as pd
from scipy.stats import spearmanr, pearsonr
from sklearn.pipeline import Pipeline
from sklearn.impute import SimpleImputer
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import RidgeCV, ElasticNetCV
from sklearn.ensemble import RandomForestRegressor, ExtraTreesRegressor, HistGradientBoostingRegressor
from sklearn.metrics import r2_score, root_mean_squared_error, mean_absolute_error, roc_auc_score
from sklearn.inspection import permutation_importance
from rdkit import Chem, DataStructs
from rdkit.Chem import AllChem, Descriptors, rdMolDescriptors, QED, rdFingerprintGenerator
from rdkit.Chem.Scaffolds import MurckoScaffold
from rdkit.ML.Scoring.Scoring import CalcBEDROC

warnings.filterwarnings("ignore")

BASE = "/workspace/abr-fabi-q1"
HOLO_DIR = f"{BASE}/gate1_docking/outputs_holo"
OUT_DIR = f"{BASE}/gate2_abr"
os.makedirs(OUT_DIR, exist_ok=True)

df_paired = pd.read_csv(f"{BASE}/chembl_fabi_paired_ic50_mic.csv")
df_ext = pd.read_csv(f"{BASE}/acs_omega_2026_external_test.csv")
holo = pd.read_csv(f"{HOLO_DIR}/gate1_holo_ensemble_scores.csv")

# Filter to 134 exact-MIC paired ChEMBL compounds
df_134 = df_paired[df_paired["has_exact_mic"] == True].copy().reset_index(drop=True)
df_134 = df_134.merge(holo, left_on="molecule_chembl_id", right_on="ligand_id", how="inner")
assert len(df_134) == 134, f"Expected 134 exact-MIC compounds, got {len(df_134)}"

# Explicit molar unit verification for pMIC and ΔpActivity
# MIC_uM = (MIC_ug_mL / MW) * 1000 ; pMIC = -log10(MIC_uM * 1e-6) = -log10(MIC_M)
df_134["MIC_uM_from_median_ug_mL"] = (df_134["median_MIC_ug_mL_all"] / df_134["mw"]) * 1000.0
df_134["pMIC_molar_calc"] = -np.log10(df_134["MIC_uM_from_median_ug_mL"] * 1e-6)
max_pmic_diff = float(np.max(np.abs(df_134["pMIC_molar_calc"] - df_134["median_pMIC_all"])))
print(f"Unit check: max |pMIC_molar_calc - median_pMIC_all| = {max_pmic_diff:.5f} log units")
# Use exact molar pMIC_molar_calc on the same -log10(M) scale as median_pIC50_Ki
df_134["pMIC"] = df_134["pMIC_molar_calc"]
df_134["pIC50"] = df_134["median_pIC50_Ki"]
df_134["delta_pActivity"] = df_134["pMIC"] - df_134["pIC50"]
df_134["is_active"] = (df_134["median_MIC_ug_mL_all"] <= 8.0).astype(int)

# Prepare external 5 compounds
df_ext5 = df_ext[df_ext["canonical_smiles"].notna() & (df_ext["canonical_smiles"].astype(str).str.strip() != "")].copy().reset_index(drop=True)
df_ext5 = df_ext5.merge(holo, left_on="compound_id", right_on="ligand_id", how="inner")
assert len(df_ext5) == 5, f"Expected 5 external compounds, got {len(df_ext5)}"

# SMARTS for pH 7.4 physiological ionization flags
ACID_SMARTS = [
    Chem.MolFromSmarts("[CX3](=O)[OX2H1]"),          # carboxylic acid
    Chem.MolFromSmarts("[SX4](=O)(=O)[OX2H1]"),     # sulfonic acid
    Chem.MolFromSmarts("[PX4](=O)([OX2H1])"),       # phosphonic/phosphoric acid
    Chem.MolFromSmarts("c1nn[nH]n1"),               # tetrazole
    Chem.MolFromSmarts("[CX3](=O)[NX3H1][SX4](=O)(=O)"),  # acylsulfonamide
]
BASE_SMARTS = [
    Chem.MolFromSmarts("[NX3;H2,H1;!$(NC=O);!$(NS=O);!$(N=*);!$(Nc)]"), # aliphatic primary/secondary amine
    Chem.MolFromSmarts("[NX3;H0;!$(NC=O);!$(NS=O);!$(N=*);!$(Nc);!$([N+](=O)[O-])]([#6])([#6])[#6]"), # aliphatic tertiary amine
    Chem.MolFromSmarts("[CX3](=[NX2])[NX3]"),       # amidine / guanidine
]

def compute_abr_descriptors(smiles, cid=""):
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"Invalid SMILES for {cid}: {smiles}")
    mw = float(Descriptors.MolWt(mol))
    clogp = float(Descriptors.MolLogP(mol))
    tpsa = float(rdMolDescriptors.CalcTPSA(mol))
    hbd = int(rdMolDescriptors.CalcNumHBD(mol))
    hba = int(rdMolDescriptors.CalcNumHBA(mol))
    rotb = int(rdMolDescriptors.CalcNumRotatableBonds(mol))
    fsp3 = float(rdMolDescriptors.CalcFractionCSP3(mol))
    qed_val = float(QED.qed(mol))
    bertz = float(Descriptors.BertzCT(mol))
    labute = float(rdMolDescriptors.CalcLabuteASA(mol))
    n_heavy = max(1, mol.GetNumHeavyAtoms())
    n_bonds = max(1, mol.GetNumBonds())
    rot_frac = float(rotb) / float(n_bonds)
    arom_rings = int(rdMolDescriptors.CalcNumAromaticRings(mol))

    # Ionization at pH 7.4
    n_acid = sum(len(mol.GetSubstructMatches(p)) for p in ACID_SMARTS)
    n_base = sum(len(mol.GetSubstructMatches(p)) for p in BASE_SMARTS)
    formal_q = int(Chem.GetFormalCharge(mol))
    est_q74 = formal_q + n_base - n_acid
    is_acidic = int(n_acid > 0 and n_base == 0)
    is_basic = int(n_base > 0 and n_acid == 0)
    is_zwit = int(n_acid > 0 and n_base > 0)
    is_neut = int(n_acid == 0 and n_base == 0 and formal_q == 0)

    # Amphiphilic proxies
    clogp_over_tpsa = clogp / (tpsa + 1.0)
    amphiphilic_prod = (clogp * tpsa) / 100.0

    # 3D ETKDGv3 conformer shape descriptors
    m3d = Chem.AddHs(mol)
    params = AllChem.ETKDGv3()
    params.randomSeed = 42
    res = AllChem.EmbedMolecule(m3d, params)
    if res != 0:
        params.useRandomCoords = True
        AllChem.EmbedMolecule(m3d, params)
    try:
        AllChem.MMFFOptimizeMolecule(m3d, maxIters=200)
    except Exception:
        pass
    npr1 = float(rdMolDescriptors.CalcNPR1(m3d))
    npr2 = float(rdMolDescriptors.CalcNPR2(m3d))
    asph = float(rdMolDescriptors.CalcAsphericity(m3d))
    globularity = float(1.0 - asph)
    pbf = float(rdMolDescriptors.CalcPBF(m3d))

    scaf = MurckoScaffold.MurckoScaffoldSmiles(mol=mol)

    return {
        "MW": round(mw, 3),
        "cLogP": round(clogp, 4),
        "TPSA": round(tpsa, 3),
        "HBD": hbd,
        "HBA": hba,
        "RotBonds": rotb,
        "Fsp3": round(fsp3, 4),
        "QED": round(qed_val, 4),
        "BertzCT": round(bertz, 3),
        "LabuteASA": round(labute, 3),
        "NPR1": round(npr1, 4),
        "NPR2": round(npr2, 4),
        "Globularity": round(globularity, 4),
        "PBF": round(pbf, 4),
        "RotBondFrac": round(rot_frac, 4),
        "AromaticRings": arom_rings,
        "est_charge_pH74": est_q74,
        "is_acidic": is_acidic,
        "is_basic": is_basic,
        "is_zwitterionic": is_zwit,
        "is_neutral": is_neut,
        "cLogP_over_TPSA": round(clogp_over_tpsa, 5),
        "amphiphilic_proxy": round(amphiphilic_prod, 4),
        "scaf_rdkit": scaf,
    }

print("Computing RDKit 2D + 3D ETKDGv3 ABR descriptors for 134 ChEMBL + 5 external compounds...")
desc_134 = pd.DataFrame([compute_abr_descriptors(s, cid) for s, cid in zip(df_134["canonical_smiles"], df_134["molecule_chembl_id"])])
df_134 = pd.concat([df_134, desc_134], axis=1)

desc_ext = pd.DataFrame([compute_abr_descriptors(s, cid) for s, cid in zip(df_ext5["canonical_smiles"], df_ext5["compound_id"])])
df_ext5 = pd.concat([df_ext5, desc_ext], axis=1)

# Save full descriptor tables
df_134.to_csv(f"{OUT_DIR}/gate2_chembl134_abr_features.csv", index=False)
df_ext5.to_csv(f"{OUT_DIR}/gate2_external5_abr_features.csv", index=False)

# Feature sets
FEAT_A = ["vina_4CV0"]
FEAT_B = [
    "vina_4D44", "vina_4ALK", "vina_4CV1", "vina_6YUR", "vina_4ALI", "vina_4CV0",
    "ensemble_boltzmann_kcal_mol", "ensemble_mean_kcal_mol",
    "cofactor_pref_nadp_minus_nadph", "best_pose_d_tyr157_OH_A",
    "best_pose_d_cofactor_A", "best_pose_d_nicotinamide_A", "n_pdbs_steric_clash_dg_gt0"
]
FEAT_C = [
    "MW", "cLogP", "TPSA", "HBD", "HBA", "RotBonds", "Fsp3", "QED", "BertzCT", "LabuteASA",
    "NPR1", "NPR2", "Globularity", "PBF", "RotBondFrac", "AromaticRings",
    "est_charge_pH74", "is_acidic", "is_basic", "is_zwitterionic", "is_neutral",
    "cLogP_over_TPSA", "amphiphilic_proxy"
]
FEAT_D = FEAT_B + FEAT_C

FEATURE_SETS = {
    "Model_A_SinglePDB_4CV0": FEAT_A,
    "Model_B_Holo_Ensemble": FEAT_B,
    "Model_C_Access_Retention": FEAT_C,
    "Model_D_Full_ABR": FEAT_D,
}

# Strict 5-fold Bemis-Murcko scaffold-grouped CV (zero scaffold leakage!)
scaf_counts = df_134.groupby("bemis_murcko_scaffold").size().sort_values(ascending=False)
fold_scafs = [[] for _ in range(5)]
fold_sizes = [0] * 5
for scaf, cnt in scaf_counts.items():
    k = int(np.argmin(fold_sizes))
    fold_scafs[k].append(scaf)
    fold_sizes[k] += cnt

fold_ids = np.zeros(len(df_134), dtype=int)
for k in range(5):
    mask = df_134["bemis_murcko_scaffold"].isin(fold_scafs[k]).values
    fold_ids[mask] = k

# Verify zero scaffold overlap across folds
for k in range(5):
    tr_scafs = set(df_134.loc[fold_ids != k, "bemis_murcko_scaffold"])
    te_scafs = set(df_134.loc[fold_ids == k, "bemis_murcko_scaffold"])
    assert len(tr_scafs & te_scafs) == 0, f"Scaffold leakage in fold {k}!"
print(f"Verified 5-fold Bemis-Murcko scaffold split (zero leakage): fold sizes = {fold_sizes}")

def make_estimators():
    return {
        "Ridge": Pipeline([
            ("imp", SimpleImputer(strategy="median")),
            ("sc", StandardScaler()),
            ("reg", RidgeCV(alphas=np.logspace(-2, 4, 49)))
        ]),
        "ElasticNet": Pipeline([
            ("imp", SimpleImputer(strategy="median")),
            ("sc", StandardScaler()),
            ("reg", ElasticNetCV(l1_ratio=[0.1, 0.3, 0.5, 0.7, 0.9], alphas=np.logspace(-3, 2, 30), cv=4, random_state=42, max_iter=5000))
        ]),
        "RandomForest": Pipeline([
            ("imp", SimpleImputer(strategy="median")),
            ("reg", RandomForestRegressor(n_estimators=400, max_depth=8, min_samples_leaf=3, random_state=42, n_jobs=-1))
        ]),
        "ExtraTrees": Pipeline([
            ("imp", SimpleImputer(strategy="median")),
            ("reg", ExtraTreesRegressor(n_estimators=400, max_depth=10, min_samples_leaf=2, random_state=42, n_jobs=-1))
        ]),
        "HistGBR": Pipeline([
            ("imp", SimpleImputer(strategy="median")),
            ("reg", HistGradientBoostingRegressor(max_depth=4, max_iter=150, learning_rate=0.05, min_samples_leaf=8, random_state=42))
        ]),
    }

def eval_oof(y_true, y_pred, y_active=None, n_boot=1000):
    rng = np.random.default_rng(42)
    n = len(y_true)
    rho, rho_p = spearmanr(y_pred, y_true)
    r, r_p = pearsonr(y_pred, y_true)
    r2 = r2_score(y_true, y_pred)
    rmse = root_mean_squared_error(y_true, y_pred)
    mae = mean_absolute_error(y_true, y_pred)

    idx = rng.integers(0, n, size=(n_boot, n))
    b_rho, b_r, b_r2, b_rmse = [], [], [], []
    for b in idx:
        rr, _ = spearmanr(y_pred[b], y_true[b])
        pp, _ = pearsonr(y_pred[b], y_true[b])
        if np.isfinite(rr): b_rho.append(rr)
        if np.isfinite(pp): b_r.append(pp)
        b_r2.append(r2_score(y_true[b], y_pred[b]))
        b_rmse.append(root_mean_squared_error(y_true[b], y_pred[b]))

    res = {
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
    }
    if y_active is not None:
        res["roc_auc"] = round(float(roc_auc_score(y_active, y_pred)), 4)
        order = np.argsort(-y_pred)
        ranked = [(float(y_pred[i]), int(y_active[i])) for i in order]
        res["bedroc_20"] = round(float(CalcBEDROC(ranked, 1, 20.0)), 4)
    return res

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

all_results = {"fold_sizes": fold_sizes, "unit_check_max_pmic_diff": round(max_pmic_diff, 5), "targets": {}}
oof_store = pd.DataFrame({
    "molecule_chembl_id": df_134["molecule_chembl_id"],
    "fold": fold_ids,
    "pIC50": df_134["pIC50"],
    "pMIC": df_134["pMIC"],
    "delta_pActivity": df_134["delta_pActivity"],
    "is_active": df_134["is_active"],
})

# Run strict 5-fold scaffold CV for both pMIC and delta_pActivity
for target_name, active_col in [("pMIC", "is_active"), ("delta_pActivity", None)]:
    y = df_134[target_name].values.astype(float)
    y_act = df_134[active_col].values.astype(int) if active_col else (df_134["delta_pActivity"].values >= -1.5).astype(int)
    target_res = {}
    oof_preds_map = {}

    for mname, cols in FEATURE_SETS.items():
        X = df_134[cols].values.astype(float)
        target_res[mname] = {}
        for ename, est_proto in make_estimators().items():
            # For Model A (1 feature), skip ElasticNet redundancy or keep all 5 consistently
            oof = np.zeros(len(df_134), dtype=float)
            for k in range(5):
                tr = fold_ids != k
                te = fold_ids == k
                from sklearn.base import clone
                m = clone(est_proto)
                m.fit(X[tr], y[tr])
                oof[te] = m.predict(X[te])
            metrics = eval_oof(y, oof, y_active=y_act)
            target_res[mname][ename] = metrics
            oof_preds_map[(mname, ename)] = oof
            oof_store[f"oof_{target_name}_{mname}_{ename}"] = np.round(oof, 4)

    # Compare every model against Model_A_SinglePDB_4CV0 Ridge baseline (and raw -vina_4CV0)
    base_pred = oof_preds_map[("Model_A_SinglePDB_4CV0", "Ridge")]
    raw_4cv0 = -df_134["vina_4CV0"].values.astype(float)
    for mname in FEATURE_SETS:
        for ename in target_res[mname]:
            p = oof_preds_map[(mname, ename)]
            target_res[mname][ename]["vs_ModelA_Ridge"] = paired_boot_delta_rho(p, base_pred, y)
            target_res[mname][ename]["vs_raw_4CV0"] = paired_boot_delta_rho(p, raw_4cv0, y)

    all_results["targets"][target_name] = target_res

# Out-of-fold permutation feature importances for Model_D_Full_ABR (ExtraTrees & Ridge) on both pMIC and delta_pActivity
perm_importances = {}
for target_name in ["pMIC", "delta_pActivity"]:
    y = df_134[target_name].values.astype(float)
    X = df_134[FEAT_D].values.astype(float)
    perm_importances[target_name] = {}
    for ename in ["Ridge", "RandomForest", "ExtraTrees"]:
        fold_imps = []
        for k in range(5):
            tr = fold_ids != k
            te = fold_ids == k
            m = make_estimators()[ename]
            m.fit(X[tr], y[tr])
            pi = permutation_importance(m, X[te], y[te], n_repeats=30, random_state=42, scoring="neg_root_mean_squared_error")
            fold_imps.append(pi.importances_mean)
        mean_imp = np.mean(fold_imps, axis=0)
        sd_imp = np.std(fold_imps, axis=0)
        order = np.argsort(-mean_imp)
        perm_importances[target_name][ename] = [
            {"feature": FEAT_D[i], "imp_rmse_mean": round(float(mean_imp[i]), 5), "imp_rmse_sd": round(float(sd_imp[i]), 5)}
            for i in order[:15]
        ]

all_results["permutation_importance_ModelD"] = perm_importances

# Univariate Spearman correlations of every descriptor with pMIC, pIC50, and delta_pActivity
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
        "rho_pMIC": round(float(r_mic), 4), "p_pMIC": float(f"{p_mic:.3e}"),
        "rho_pIC50": round(float(r_ic), 4), "p_pIC50": float(f"{p_ic:.3e}"),
        "rho_delta_pActivity": round(float(r_gap), 4), "p_delta_pActivity": float(f"{p_gap:.3e}"),
    })
df_uni = pd.DataFrame(uni_rows).sort_values("rho_delta_pActivity", key=np.abs, ascending=False)
df_uni.to_csv(f"{OUT_DIR}/gate2_univariate_correlations.csv", index=False)
all_results["top_univariate_delta_pActivity"] = df_uni.head(12).to_dict(orient="records")

# Mechanistic diagnosis of the 3 potent enzyme failures
FAIL_IDS = ["CHEMBL3322721", "CHEMBL4204517", "CHEMBL5527839"]
fail_diag = []
for cid in FAIL_IDS:
    sub = df_134[df_134["molecule_chembl_id"] == cid]
    if len(sub) == 0:
        continue
    r = sub.iloc[0]
    oof_r = oof_store[oof_store["molecule_chembl_id"] == cid].iloc[0]
    fail_diag.append({
        "molecule_chembl_id": cid,
        "pIC50": round(float(r["pIC50"]), 3),
        "pMIC": round(float(r["pMIC"]), 3),
        "MIC_ug_mL": float(r["median_MIC_ug_mL_all"]),
        "delta_pActivity": round(float(r["delta_pActivity"]), 3),
        "oof_pred_pMIC_ModelD_ET": float(oof_r["oof_pMIC_Model_D_Full_ABR_ExtraTrees"]),
        "oof_pred_pMIC_ModelD_Ridge": float(oof_r["oof_pMIC_Model_D_Full_ABR_Ridge"]),
        "oof_pred_gap_ModelD_ET": float(oof_r["oof_delta_pActivity_Model_D_Full_ABR_ExtraTrees"]),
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
        "is_acidic": int(r["is_acidic"]),
        "is_basic": int(r["is_basic"]),
        "QED": float(r["QED"]),
    })
all_results["potent_enzyme_failures_diagnosis"] = fail_diag

# Train final full-134 Model D (Ridge + ExtraTrees + RandomForest) & predict 5 external ACS Omega compounds
mfpgen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
fps_134 = [mfpgen.GetFingerprint(Chem.MolFromSmiles(s)) for s in df_134["canonical_smiles"]]
ids_134 = df_134["molecule_chembl_id"].tolist()

X_tr_D = df_134[FEAT_D].values.astype(float)
X_ext_D = df_ext5[FEAT_D].values.astype(float)

final_models = {}
for target_name in ["pMIC", "delta_pActivity"]:
    y_tr = df_134[target_name].values.astype(float)
    final_models[target_name] = {}
    for ename in ["Ridge", "RandomForest", "ExtraTrees"]:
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
    pmic_ridge = float(final_models["pMIC"]["Ridge"].predict(x_row)[0])
    pmic_rf = float(final_models["pMIC"]["RandomForest"].predict(x_row)[0])
    pmic_et = float(final_models["pMIC"]["ExtraTrees"].predict(x_row)[0])
    gap_ridge = float(final_models["delta_pActivity"]["Ridge"].predict(x_row)[0])
    gap_et = float(final_models["delta_pActivity"]["ExtraTrees"].predict(x_row)[0])

    ext_preds.append({
        "compound_id": r["compound_id"],
        "compound_name": r["compound_name"],
        "obs_atcc29213_pMIC": float(r["atcc29213_pMIC"]),
        "obs_23MR_pMIC": float(r["s23mr_pMIC"]),
        "obs_atcc29213_MIC_ug_mL": float(r["atcc29213_MIC_ug_mL"]),
        "pred_pMIC_ABR_ExtraTrees": round(pmic_et, 3),
        "pred_pMIC_ABR_RF": round(pmic_rf, 3),
        "pred_pMIC_ABR_Ridge": round(pmic_ridge, 3),
        "pred_delta_pActivity_ET": round(gap_et, 3),
        "pred_delta_pActivity_Ridge": round(gap_ridge, 3),
        "ecfp4_Tmax_to_134": tmax,
        "ecfp4_NN_in_134": nn_id,
        "in_applicability_domain_Tmax_ge_0p30": bool(tmax >= 0.30),
        "holo_boltzmann_kcal_mol": float(r["ensemble_boltzmann_kcal_mol"]),
        "holo_mean_kcal_mol": float(r["ensemble_mean_kcal_mol"]),
        "holo_rank_boltzmann_of_189": int(r["rank_ensemble_boltzmann"]),
        "holo_n_clashes_of_6": int(r["n_pdbs_steric_clash_dg_gt0"]),
        "MW": float(r["MW"]),
        "cLogP": float(r["cLogP"]),
        "TPSA": float(r["TPSA"]),
        "Fsp3": float(r["Fsp3"]),
        "Globularity": float(r["Globularity"]),
        "est_charge_pH74": int(r["est_charge_pH74"]),
    })

all_results["external_acs_omega_5_abr_predictions"] = ext_preds
pd.DataFrame(ext_preds).to_csv(f"{OUT_DIR}/gate2_external5_abr_predictions.csv", index=False)
oof_store.to_csv(f"{OUT_DIR}/gate2_oof_predictions_134.csv", index=False)

with open(f"{OUT_DIR}/gate2_abr_results.json", "w") as f:
    json.dump(all_results, f, indent=2)

print("\n=== GATE 2 SUMMARY: 5-FOLD BEMIS-MURCKO SCAFFOLD CV (n=134) ===")
for tname in ["pMIC", "delta_pActivity"]:
    print(f"\n--- Target: {tname} ---")
    for mname in FEATURE_SETS:
        # Print best estimator by Spearman rho and Ridge
        best_e = max(all_results["targets"][tname][mname].items(), key=lambda kv: kv[1]["spearman_rho"])
        for ename in ["Ridge", best_e[0]] if best_e[0] != "Ridge" else ["Ridge"]:
            m = all_results["targets"][tname][mname][ename]
            vs = m["vs_ModelA_Ridge"]
            print(f"  {mname:26s} [{ename:12s}]: rho={m['spearman_rho']:+.4f} {m['spearman_ci95']} | r={m['pearson_r']:+.4f} | R2={m['r2']:+.4f} | RMSE={m['rmse']:.4f} | AUC={m.get('roc_auc',0):.4f} | BEDROC20={m.get('bedroc_20',0):.4f} | Δrho_vs_A={vs['delta_rho']:+.4f} (p={vs['p_boot_2sided']})")

print("\n=== EXTERNAL 5 ACS OMEGA PREDICTIONS ===")
for r in ext_preds:
    print(f"  {r['compound_id']:15s} ({r['compound_name']:18s}): obs_pMIC={r['obs_atcc29213_pMIC']:.2f} | ABR_ET={r['pred_pMIC_ABR_ExtraTrees']:.2f} ABR_RF={r['pred_pMIC_ABR_RF']:.2f} ABR_Ridge={r['pred_pMIC_ABR_Ridge']:.2f} | Tmax={r['ecfp4_Tmax_to_134']:.3f} ({r['ecfp4_NN_in_134']}) | Clashes={r['holo_n_clashes_of_6']}/6")
