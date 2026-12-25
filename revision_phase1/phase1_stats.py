"""Phase 1 revision statistics for the S. aureus FabI JCIM manuscript.
All inputs are the clean single-cofactor outputs in /workspace/abr-fabi-q1.
Outputs: results/*.csv and results/phase1_summary.json
"""
import json, numpy as np, pandas as pd
from scipy.stats import spearmanr, pearsonr, wilcoxon
from sklearn.model_selection import GroupKFold
from sklearn.pipeline import Pipeline
from sklearn.impute import SimpleImputer
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import RidgeCV, ElasticNetCV
from sklearn.ensemble import RandomForestRegressor, ExtraTreesRegressor, HistGradientBoostingRegressor
from sklearn.metrics import roc_auc_score, r2_score, mean_squared_error, mean_absolute_error

B = '/workspace/abr-fabi-q1/'
OUT = 'results/'
NB = 5000
SEED = 42

oof = pd.read_csv(B + 'gate2_abr/gate2_oof_predictions.csv')
feat = pd.read_csv(B + 'gate2_abr/gate2_chembl134_abr_features.csv')
enz = pd.read_csv(B + 'chembl_fabi_ic50.csv')
mic = pd.read_csv(B + 'chembl_sa_mic_records_paired.csv')

FEAT_A = ["vina_4CV0"]
FEAT_B = ["vina_4D44", "vina_4ALK", "vina_4CV1", "vina_6YUR", "vina_4ALI", "vina_4CV0",
          "ensemble_boltzmann_kcal_mol", "ensemble_mean_kcal_mol", "cofactor_pref_nadp_minus_nadph",
          "best_pose_d_tyr157_OH_A", "best_pose_d_cofactor_A", "best_pose_d_nicotinamide_A", "n_pdbs_steric_clash_dg_gt0"]
FEAT_C = ["MW", "cLogP", "TPSA", "HBD", "HBA", "RotBonds", "Fsp3", "QED", "BertzCT", "LabuteASA",
          "NPR1", "NPR2", "Globularity", "PBF", "RotBondFrac", "AromaticRings", "est_charge_pH74",
          "is_acidic", "is_basic", "is_zwitterionic", "is_neutral", "cLogP_over_TPSA", "amphiphilic_proxy"]
FEAT_D = FEAT_B + FEAT_C
SETS = {'A': FEAT_A, 'B': FEAT_B, 'C': FEAT_C, 'D': FEAT_D}
MODELNAME = {'A': 'Model_A_SinglePDB_4CV0', 'B': 'Model_B_Holo_Ensemble', 'C': 'Model_C_Access_Retention', 'D': 'Model_D_Full_ABR'}
ESTS = ['Ridge', 'ElasticNet', 'RandomForest', 'ExtraTrees', 'HistGBR']

def make_est(name):
    if name == 'Ridge':
        return Pipeline([("imp", SimpleImputer(strategy="median")), ("sc", StandardScaler()), ("reg", RidgeCV(alphas=np.logspace(-2, 4, 49)))])
    if name == 'ElasticNet':
        return Pipeline([("imp", SimpleImputer(strategy="median")), ("sc", StandardScaler()), ("reg", ElasticNetCV(l1_ratio=[0.1, 0.3, 0.5, 0.7, 0.9], alphas=np.logspace(-3, 2, 25), cv=4, random_state=42, max_iter=5000))])
    if name == 'RandomForest':
        return Pipeline([("imp", SimpleImputer(strategy="median")), ("reg", RandomForestRegressor(n_estimators=400, max_depth=8, min_samples_leaf=3, random_state=42, n_jobs=1))])
    if name == 'ExtraTrees':
        return Pipeline([("imp", SimpleImputer(strategy="median")), ("reg", ExtraTreesRegressor(n_estimators=400, max_depth=10, min_samples_leaf=2, random_state=42, n_jobs=1))])
    if name == 'HistGBR':
        return Pipeline([("imp", SimpleImputer(strategy="median")), ("reg", HistGradientBoostingRegressor(max_depth=4, max_iter=150, learning_rate=0.05, min_samples_leaf=8, random_state=42))])
    raise ValueError(name)

def bedroc(labels_sorted, alpha=20.0):
    lab = np.asarray(labels_sorted); N = len(lab); n = int(lab.sum())
    if n == 0 or n == N: return np.nan
    Ra = n / N
    ranks = np.where(lab == 1)[0] + 1
    s = np.exp(-alpha * ranks / N).sum()
    rie = s / ((n / N) * (1 - np.exp(-alpha)) / (np.exp(alpha / N) - 1))
    fac = Ra * np.sinh(alpha / 2) / (np.cosh(alpha / 2) - np.cosh(alpha / 2 - alpha * Ra))
    return rie * fac + 1 / (1 - np.exp(alpha * (1 - Ra)))

def metrics(y, p, labels=None):
    y = np.asarray(y, float); p = np.asarray(p, float)
    out = dict(n=len(y), rho=spearmanr(y, p)[0], pearson_r=pearsonr(y, p)[0] if np.std(p) > 0 else np.nan,
               R2=r2_score(y, p), RMSE=float(np.sqrt(mean_squared_error(y, p))), MAE=float(mean_absolute_error(y, p)))
    if labels is not None and len(set(labels)) == 2:
        out['AUC'] = roc_auc_score(labels, p)
        out['BEDROC20'] = bedroc(np.asarray(labels)[np.argsort(-p, kind='stable')])
    return out

# ---------- master table ----------
d = oof.merge(feat[['molecule_chembl_id', 'mw', 'fabi_types', 'median_pIC50', 'median_pKi', 'vina_4CV0', 'vina_4ALI',
                    'ensemble_harmonic_rank', 'ensemble_boltzmann_kcal_mol', 'ensemble_mean_kcal_mol']], on='molecule_chembl_id')
assert len(d) == 134
F = feat.set_index('molecule_chembl_id').loc[d.molecule_chembl_id].reset_index()
ids = list(d.molecule_chembl_id)

# endpoint audit
enz134 = enz[enz.molecule_chembl_id.isin(ids)]
types = enz134.groupby('molecule_chembl_id').standard_type.apply(lambda s: '+'.join(sorted(set(s))))
d['enzyme_types'] = d.molecule_chembl_id.map(types)

mic_exact = mic[(mic.molecule_chembl_id.isin(ids)) & (mic.standard_relation.astype(str).str.strip() == '=')].copy()
flag = mic_exact.fabi_overexpr.astype(bool) | mic_exact.resistance_selection.astype(bool) | mic_exact.data_validity_comment.notna()
mic_unflag = mic_exact[~flag]

def pmic_from_mass(df):
    g = df.groupby('molecule_chembl_id')
    mass = g.mic_ug_mL.median()
    mw = feat.set_index('molecule_chembl_id').mw
    return -np.log10(mass * 1e-3 / mw.loc[mass.index])

pmic_logmedian = mic_exact.groupby('molecule_chembl_id').pMIC.median()
pmic_massmedian = pmic_from_mass(mic_exact)
pmic_unflag_logmedian = mic_unflag.groupby('molecule_chembl_id').pMIC.median()
pmic_unflag_massmedian = pmic_from_mass(mic_unflag)

ic50 = enz134[enz134.standard_type == 'IC50'].groupby('molecule_chembl_id').pActivity.median()

audit = pd.DataFrame({'molecule_chembl_id': ids})
audit['enzyme_types'] = audit.molecule_chembl_id.map(types)
audit['pEnz'] = d.pIC50.values
audit['pIC50_only'] = audit.molecule_chembl_id.map(ic50)
audit['pMIC_archived'] = d.pMIC.values
audit['pMIC_log_median'] = audit.molecule_chembl_id.map(pmic_logmedian)
audit['pMIC_mass_median'] = audit.molecule_chembl_id.map(pmic_massmedian)
audit['pMIC_unflagged_log_median'] = audit.molecule_chembl_id.map(pmic_unflag_logmedian)
audit['n_exact_mic'] = audit.molecule_chembl_id.map(mic_exact.groupby('molecule_chembl_id').size())
audit['n_unflagged_mic'] = audit.molecule_chembl_id.map(mic_unflag.groupby('molecule_chembl_id').size()).fillna(0).astype(int)
audit['mw'] = d.mw.values
audit['fold'] = d.fold.values
audit['scaffold'] = d.bemis_murcko_scaffold.values
audit.to_csv(OUT + 'endpoint_audit.csv', index=False)

summary = {}
summary['enzyme_type_counts'] = audit.enzyme_types.value_counts().to_dict()
summary['flag_counts_exact_records'] = dict(exact_records=int(len(mic_exact)), overexpression=int(mic_exact.fabi_overexpr.sum()),
    resistance_selection=int(mic_exact.resistance_selection.sum()), validity_comment=int(mic_exact.data_validity_comment.notna().sum()),
    any_flag=int(flag.sum()), unflagged=int((~flag).sum()))
diff = (audit.pMIC_log_median - audit.pMIC_mass_median).abs()
summary['pmic_aggregation'] = dict(n_diff_gt_1e4=int((diff > 1e-4).sum()), max_abs_diff=float(diff.max()),
    archived_equals_mass_median_maxdiff=float((audit.pMIC_archived - audit.pMIC_mass_median).abs().max()),
    archived_vs_log_median_maxdiff=float((audit.pMIC_archived - audit.pMIC_log_median).abs().max()))
summary['compounds_without_unflagged_mic'] = int((audit.n_unflagged_mic == 0).sum())
summary['compounds_without_ic50'] = int(audit.pIC50_only.isna().sum())

# ---------- 1. scaffold-cluster bootstrap for all 40 models + baselines ----------
scaf = d.bemis_murcko_scaffold.values
uniq = np.unique(scaf)
by = {s: np.where(scaf == s)[0] for s in uniq}
rng = np.random.default_rng(SEED)
boots = [np.concatenate([by[s] for s in rng.choice(uniq, len(uniq), replace=True)]) for _ in range(NB)]
rngc = np.random.default_rng(SEED)
cboots = [rngc.integers(0, len(d), len(d)) for _ in range(NB)]

def rho(y, p):
    if np.std(p) == 0: return np.nan
    return spearmanr(y, p)[0]

def boot_ci(y, p, bl):
    v = np.array([rho(y[ix], p[ix]) for ix in bl]); v = v[~np.isnan(v)]
    return float(np.percentile(v, 2.5)), float(np.percentile(v, 97.5))

def boot_delta(y, p_base, p_new, bl):
    v = np.array([rho(y[ix], p_new[ix]) - rho(y[ix], p_base[ix]) for ix in bl]); v = v[~np.isnan(v)]
    lo, hi = np.percentile(v, [2.5, 97.5])
    pv = 2 * min((v <= 0).mean(), (v >= 0).mean())
    return dict(delta_rho=float(rho(y, p_new) - rho(y, p_base)), ci_lo=float(lo), ci_hi=float(hi), p=float(min(1.0, pv)), n_boot_valid=int(len(v)))

yp = d.pMIC.values.astype(float)
yd = d.delta_pActivity.values.astype(float)
lab_p = (d.median_MIC_ug_mL_all.values <= 8).astype(int)
lab_d = (yd >= -1.5).astype(int)

preds = {'pMIC': {}, 'delta_pActivity': {}}
for t in preds:
    for m, mn in MODELNAME.items():
        for e in ESTS:
            preds[t][f'{m}_{e}'] = d[f'oof_{t}_{mn}_{e}'].values.astype(float)
preds['pMIC']['baseline_raw_4CV0'] = -d.vina_4CV0.values
preds['pMIC']['baseline_raw_4ALI'] = -d.vina_4ALI.values
preds['pMIC']['baseline_harmonic_consensus'] = -d.ensemble_harmonic_rank.values
preds['pMIC']['baseline_boltzmann_consensus'] = -d.ensemble_boltzmann_kcal_mol.values
preds['pMIC']['baseline_pEnz'] = d.pIC50.values.astype(float)

json.dump({'note': 'predictions stored separately'}, open(OUT + '_placeholder.json', 'w'))
import os; os.remove(OUT + '_placeholder.json')

rows = []
for t, y, lab in [('pMIC', yp, lab_p), ('delta_pActivity', yd, lab_d)]:
    for k, p in preds[t].items():
        m = metrics(y, p, lab)
        clo, chi = boot_ci(y, p, cboots)
        slo, shi = boot_ci(y, p, boots)
        rows.append(dict(target=t, predictor=k, **m, compound_ci_lo=clo, compound_ci_hi=chi, scaffold_ci_lo=slo, scaffold_ci_hi=shi))
allmodels = pd.DataFrame(rows)
allmodels.to_csv(OUT + 'cluster_bootstrap_all_models.csv', index=False)
print(allmodels[['target', 'predictor', 'rho', 'R2', 'AUC', 'BEDROC20', 'scaffold_ci_lo', 'scaffold_ci_hi']].round(3).to_string())
