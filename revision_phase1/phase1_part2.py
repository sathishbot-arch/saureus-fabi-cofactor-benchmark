import json, numpy as np, pandas as pd
from scipy.stats import spearmanr
from sklearn.model_selection import GroupKFold
from sklearn.pipeline import Pipeline
from sklearn.impute import SimpleImputer
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import RidgeCV, Ridge
from sklearn.ensemble import ExtraTreesRegressor
from sklearn.metrics import r2_score, mean_squared_error, mean_absolute_error, roc_auc_score

B = '/workspace/abr-fabi-q1/'; OUT = 'results/'; NB = 5000; SEED = 42
oof = pd.read_csv(B + 'gate2_abr/gate2_oof_predictions.csv')
feat = pd.read_csv(B + 'gate2_abr/gate2_chembl134_abr_features.csv')
enz = pd.read_csv(B + 'chembl_fabi_ic50.csv'); mic = pd.read_csv(B + 'chembl_sa_mic_records_paired.csv')
audit = pd.read_csv(OUT + 'endpoint_audit.csv')
FEAT_A = ["vina_4CV0"]
FEAT_B = ["vina_4D44", "vina_4ALK", "vina_4CV1", "vina_6YUR", "vina_4ALI", "vina_4CV0", "ensemble_boltzmann_kcal_mol", "ensemble_mean_kcal_mol", "cofactor_pref_nadp_minus_nadph", "best_pose_d_tyr157_OH_A", "best_pose_d_cofactor_A", "best_pose_d_nicotinamide_A", "n_pdbs_steric_clash_dg_gt0"]
FEAT_C = ["MW", "cLogP", "TPSA", "HBD", "HBA", "RotBonds", "Fsp3", "QED", "BertzCT", "LabuteASA", "NPR1", "NPR2", "Globularity", "PBF", "RotBondFrac", "AromaticRings", "est_charge_pH74", "is_acidic", "is_basic", "is_zwitterionic", "is_neutral", "cLogP_over_TPSA", "amphiphilic_proxy"]
FEAT_D = FEAT_B + FEAT_C
SETS = {'A': FEAT_A, 'B': FEAT_B, 'C': FEAT_C, 'D': FEAT_D}
MN = {'A': 'Model_A_SinglePDB_4CV0', 'B': 'Model_B_Holo_Ensemble', 'C': 'Model_C_Access_Retention', 'D': 'Model_D_Full_ABR'}
ESTS = ['Ridge', 'ElasticNet', 'RandomForest', 'ExtraTrees', 'HistGBR']

d = oof.merge(feat[['molecule_chembl_id', 'mw', 'vina_4CV0', 'vina_4ALI', 'ensemble_harmonic_rank', 'ensemble_boltzmann_kcal_mol']], on='molecule_chembl_id')
F = feat.set_index('molecule_chembl_id').loc[d.molecule_chembl_id].reset_index()
ids = list(d.molecule_chembl_id)
yp = d.pMIC.values.astype(float); yd = d.delta_pActivity.values.astype(float)

def ridge_pipe():
    return Pipeline([("imp", SimpleImputer(strategy="median")), ("sc", StandardScaler()), ("reg", RidgeCV(alphas=np.logspace(-2, 4, 49)))])
def et_pipe():
    return Pipeline([("imp", SimpleImputer(strategy="median")), ("reg", ExtraTreesRegressor(n_estimators=400, max_depth=10, min_samples_leaf=2, random_state=42, n_jobs=1))])

def cv_predict(X, y, splits, maker):
    o = np.full(len(y), np.nan)
    for tr, te in splits:
        m = maker(); m.fit(X[tr], y[tr]); o[te] = m.predict(X[te])
    return o

def scaffold_splits(scaffolds):
    g = np.asarray(scaffolds).astype(str)
    return list(GroupKFold(n_splits=5).split(np.zeros(len(g)), groups=g))

def rho(y, p):
    if np.std(p) == 0 or len(y) < 3: return np.nan
    return spearmanr(y, p)[0]

def make_boots(scaffolds, nb=NB, seed=SEED):
    scaf = np.asarray(scaffolds).astype(str); uniq = np.unique(scaf)
    by = {s: np.where(scaf == s)[0] for s in uniq}
    rng = np.random.default_rng(seed)
    return [np.concatenate([by[s] for s in rng.choice(uniq, len(uniq), replace=True)]) for _ in range(nb)]

def ci(y, p, bl):
    v = np.array([rho(y[ix], p[ix]) for ix in bl]); v = v[~np.isnan(v)]
    return float(np.percentile(v, 2.5)), float(np.percentile(v, 97.5))

def delta(y, pb, pn, bl):
    v = np.array([rho(y[ix], pn[ix]) - rho(y[ix], pb[ix]) for ix in bl]); v = v[~np.isnan(v)]
    lo, hi = np.percentile(v, [2.5, 97.5]); pv = min(1.0, 2 * min((v <= 0).mean(), (v >= 0).mean()))
    return dict(delta_rho=float(rho(y, pn) - rho(y, pb)), ci_lo=float(lo), ci_hi=float(hi), p=float(pv))

boots = make_boots(d.bemis_murcko_scaffold)
summary = {}

# ---------- enzyme-potency-informed models on original scaffold folds ----------
splits = scaffold_splits(d.bemis_murcko_scaffold)
# verify folds match archived fold ids
fchk = np.zeros(len(d), int)
for k, (tr, te) in enumerate(splits): fchk[te] = k
summary['folds_match_archived'] = bool((fchk == d.fold.values).all())

penz = d.pIC50.values.astype(float)
inf = {'pEnz_only': penz.copy()}
mean_corr = np.full(len(d), np.nan)
for tr, te in splits:
    mean_corr[te] = penz[te] + np.mean(yp[tr] - penz[tr])
inf['pEnz_plus_train_mean_shift'] = mean_corr
for s in ['C', 'D']:
    X = F[SETS[s]].values.astype(float)
    corr = np.full(len(d), np.nan)
    for tr, te in splits:
        m = ridge_pipe(); m.fit(X[tr], (yp - penz)[tr]); corr[te] = m.predict(X[te])
    inf[f'pEnz_plus_shift_from_{s}_Ridge'] = penz + corr
    # direct model with pEnz as a feature
    Xd = np.column_stack([penz, X])
    inf[f'direct_Ridge_pEnz_plus_{s}'] = cv_predict(Xd, yp, splits, ridge_pipe)
lab_p = (d.median_MIC_ug_mL_all.values <= 8).astype(int)
rows = []
for k, p in inf.items():
    lo, hi = ci(yp, p, boots)
    rows.append(dict(predictor=k, rho=rho(yp, p), scaffold_ci_lo=lo, scaffold_ci_hi=hi, R2=r2_score(yp, p),
                     RMSE=float(np.sqrt(mean_squared_error(yp, p))), MAE=float(mean_absolute_error(yp, p)), AUC=roc_auc_score(lab_p, p)))
infdf = pd.DataFrame(rows); infdf.to_csv(OUT + 'enzyme_informed_scaffold_cv.csv', index=False)
print(infdf.round(3).to_string())
pd.DataFrame({'molecule_chembl_id': ids, **inf}).to_csv(OUT + 'enzyme_informed_scaffold_cv_predictions.csv', index=False)

# ---------- paired comparisons ----------
P = {}
for m in MN:
    for e in ESTS:
        P[f'pMIC_{m}_{e}'] = d[f'oof_pMIC_{MN[m]}_{e}'].values.astype(float)
        P[f'dP_{m}_{e}'] = d[f'oof_delta_pActivity_{MN[m]}_{e}'].values.astype(float)
P['pMIC_raw_4CV0'] = -d.vina_4CV0.values; P['pMIC_raw_4ALI'] = -d.vina_4ALI.values
P['pMIC_harmonic'] = -d.ensemble_harmonic_rank.values
for k, v in inf.items(): P['pMIC_' + k] = v

def best(prefix, m, y):
    return max(ESTS, key=lambda e: rho(y, P[f'{prefix}_{m}_{e}']))
comps = []
def add(label, target, base, new):
    y = yp if target == 'pMIC' else yd
    r = delta(y, P[base], P[new], boots)
    comps.append(dict(comparison=label, target=target, baseline=base, model=new, rho_baseline=rho(y, P[base]), rho_model=rho(y, P[new]), **r))

bp = {m: best('pMIC', m, yp) for m in MN}; bd = {m: best('dP', m, yd) for m in MN}
summary['best_estimators'] = {'pMIC': bp, 'delta_pActivity': bd}
for e in ESTS:
    add(f'pMIC D vs C, same estimator ({e})', 'pMIC', f'pMIC_C_{e}', f'pMIC_D_{e}')
add(f'pMIC D ({bp["D"]}) vs C ({bp["C"]}), best vs best', 'pMIC', f'pMIC_C_{bp["C"]}', f'pMIC_D_{bp["D"]}')
add(f'pMIC D ({bp["D"]}) vs A ({bp["A"]}), best vs best [original headline]', 'pMIC', f'pMIC_A_{bp["A"]}', f'pMIC_D_{bp["D"]}')
add(f'pMIC D ({bp["D"]}) vs B ({bp["B"]}), best vs best', 'pMIC', f'pMIC_B_{bp["B"]}', f'pMIC_D_{bp["D"]}')
add(f'pMIC D ({bp["D"]}) vs raw 4CV0 score', 'pMIC', 'pMIC_raw_4CV0', f'pMIC_D_{bp["D"]}')
add(f'pMIC D ({bp["D"]}) vs raw 4ALI score', 'pMIC', 'pMIC_raw_4ALI', f'pMIC_D_{bp["D"]}')
add(f'pMIC D ({bp["D"]}) vs unfitted harmonic-rank consensus', 'pMIC', 'pMIC_harmonic', f'pMIC_D_{bp["D"]}')
add(f'pMIC C ({bp["C"]}) vs unfitted harmonic-rank consensus', 'pMIC', 'pMIC_harmonic', f'pMIC_C_{bp["C"]}')
add('pMIC unfitted harmonic-rank consensus vs raw 4ALI score', 'pMIC', 'pMIC_raw_4ALI', 'pMIC_harmonic')
add(f'pMIC D ({bp["D"]}) vs pEnz', 'pMIC', 'pMIC_pEnz_only', f'pMIC_D_{bp["D"]}')
add('pMIC pEnz+shift(D) vs pEnz+mean shift', 'pMIC', 'pMIC_pEnz_plus_train_mean_shift', 'pMIC_pEnz_plus_shift_from_D_Ridge')
add('pMIC pEnz+shift(D) vs pEnz+shift(C)', 'pMIC', 'pMIC_pEnz_plus_shift_from_C_Ridge', 'pMIC_pEnz_plus_shift_from_D_Ridge')
add('pMIC pEnz+shift(C) vs pEnz+mean shift', 'pMIC', 'pMIC_pEnz_plus_train_mean_shift', 'pMIC_pEnz_plus_shift_from_C_Ridge')
add('pMIC direct Ridge pEnz+D vs direct Ridge pEnz+C', 'pMIC', 'pMIC_direct_Ridge_pEnz_plus_C', 'pMIC_direct_Ridge_pEnz_plus_D')
for e in ESTS:
    add(f'delta_pActivity D vs C, same estimator ({e})', 'delta_pActivity', f'dP_C_{e}', f'dP_D_{e}')
add(f'delta_pActivity D ({bd["D"]}) vs C ({bd["C"]}), best vs best', 'delta_pActivity', f'dP_C_{bd["C"]}', f'dP_D_{bd["D"]}')
add(f'delta_pActivity D ({bd["D"]}) vs A ({bd["A"]}), best vs best', 'delta_pActivity', f'dP_A_{bd["A"]}', f'dP_D_{bd["D"]}')
add(f'delta_pActivity D ({bd["D"]}) vs B ({bd["B"]}), best vs best', 'delta_pActivity', f'dP_B_{bd["B"]}', f'dP_D_{bd["D"]}')
cdf = pd.DataFrame(comps); cdf.to_csv(OUT + 'paired_cluster_bootstrap_comparisons.csv', index=False)
print(cdf[['comparison', 'rho_baseline', 'rho_model', 'delta_rho', 'ci_lo', 'ci_hi', 'p']].round(3).to_string())
json.dump(summary, open(OUT + 'part2_summary.json', 'w'), indent=1)
