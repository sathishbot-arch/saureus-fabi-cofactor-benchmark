import json, numpy as np, pandas as pd
from scipy.stats import spearmanr
from sklearn.model_selection import GroupKFold
from sklearn.pipeline import Pipeline
from sklearn.impute import SimpleImputer
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import RidgeCV
from sklearn.ensemble import ExtraTreesRegressor
from sklearn.metrics import r2_score, mean_squared_error

B = '/workspace/abr-fabi-q1/'; OUT = 'results/'; NB = 5000
oof = pd.read_csv(B + 'gate2_abr/gate2_oof_predictions.csv')
feat = pd.read_csv(B + 'gate2_abr/gate2_chembl134_abr_features.csv')
audit = pd.read_csv(OUT + 'endpoint_audit.csv')
FEAT_B = ["vina_4D44", "vina_4ALK", "vina_4CV1", "vina_6YUR", "vina_4ALI", "vina_4CV0", "ensemble_boltzmann_kcal_mol", "ensemble_mean_kcal_mol", "cofactor_pref_nadp_minus_nadph", "best_pose_d_tyr157_OH_A", "best_pose_d_cofactor_A", "best_pose_d_nicotinamide_A", "n_pdbs_steric_clash_dg_gt0"]
FEAT_C = ["MW", "cLogP", "TPSA", "HBD", "HBA", "RotBonds", "Fsp3", "QED", "BertzCT", "LabuteASA", "NPR1", "NPR2", "Globularity", "PBF", "RotBondFrac", "AromaticRings", "est_charge_pH74", "is_acidic", "is_basic", "is_zwitterionic", "is_neutral", "cLogP_over_TPSA", "amphiphilic_proxy"]
FEAT_D = FEAT_B + FEAT_C
MN = {'A': 'Model_A_SinglePDB_4CV0', 'B': 'Model_B_Holo_Ensemble', 'C': 'Model_C_Access_Retention', 'D': 'Model_D_Full_ABR'}
ESTS = ['Ridge', 'ElasticNet', 'RandomForest', 'ExtraTrees', 'HistGBR']
d = oof.merge(feat[['molecule_chembl_id', 'mw', 'vina_4CV0', 'vina_4ALI', 'ensemble_harmonic_rank']], on='molecule_chembl_id')
F = feat.set_index('molecule_chembl_id').loc[d.molecule_chembl_id].reset_index()
audit = audit.set_index('molecule_chembl_id').loc[d.molecule_chembl_id].reset_index()

def ridge_pipe():
    return Pipeline([("imp", SimpleImputer(strategy="median")), ("sc", StandardScaler()), ("reg", RidgeCV(alphas=np.logspace(-2, 4, 49)))])
def et_pipe():
    return Pipeline([("imp", SimpleImputer(strategy="median")), ("reg", ExtraTreesRegressor(n_estimators=400, max_depth=10, min_samples_leaf=2, random_state=42, n_jobs=1))])
def rho(y, p):
    if np.std(p) == 0 or len(y) < 3: return np.nan
    return spearmanr(y, p)[0]
def make_boots(scaffolds, nb=NB, seed=42):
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
    return float(rho(y, pn) - rho(y, pb)), float(lo), float(hi), float(pv)

def refit(mask, y, cols, maker, groups=None, splits=None):
    idx = np.where(mask)[0]
    X = F[cols].values.astype(float)[idx]; yy = y[idx]
    if splits is None:
        g = d.bemis_murcko_scaffold.values[idx].astype(str)
        splits = list(GroupKFold(n_splits=5).split(X, groups=g))
    o = np.full(len(idx), np.nan)
    for tr, te in splits:
        m = maker(); m.fit(X[tr], yy[tr]); o[te] = m.predict(X[te])
    return idx, o

# ---------- BEDROC prevalence-matched nulls ----------
def bedroc(labels_sorted, alpha=20.0):
    lab = np.asarray(labels_sorted); N = len(lab); n = int(lab.sum()); Ra = n / N
    ranks = np.where(lab == 1)[0] + 1
    s = np.exp(-alpha * ranks / N).sum()
    rie = s / ((n / N) * (1 - np.exp(-alpha)) / (np.exp(alpha / N) - 1))
    fac = Ra * np.sinh(alpha / 2) / (np.cosh(alpha / 2) - np.cosh(alpha / 2 - alpha * Ra))
    return rie * fac + 1 / (1 - np.exp(alpha * (1 - Ra)))
rng = np.random.default_rng(1)
brows = []
yp = d.pMIC.values.astype(float); yd = d.delta_pActivity.values.astype(float)
labp = (d.median_MIC_ug_mL_all.values <= 8).astype(int); labd = (yd >= -1.5).astype(int)
nulls = {}
for tname, lab in [('pMIC', labp), ('delta_pActivity', labd)]:
    nulls[tname] = np.array([bedroc(rng.permutation(lab)) for _ in range(20000)])
preds = {}
for t in ['pMIC', 'delta_pActivity']:
    for m in MN:
        for e in ESTS:
            preds[(t, f'{m}_{e}')] = d[f'oof_{t}_{MN[m]}_{e}'].values.astype(float)
preds[('pMIC', 'raw_4CV0')] = -d.vina_4CV0.values
preds[('pMIC', 'raw_4ALI')] = -d.vina_4ALI.values
preds[('pMIC', 'harmonic_consensus')] = -d.ensemble_harmonic_rank.values
for (t, k), p in preds.items():
    lab = labp if t == 'pMIC' else labd
    obs = bedroc(lab[np.argsort(-p, kind='stable')]); nl = nulls[t]
    brows.append(dict(target=t, predictor=k, positives=int(lab.sum()), n=len(lab), BEDROC20=obs, null_mean=nl.mean(),
                      null_lo=np.percentile(nl, 2.5), null_hi=np.percentile(nl, 97.5), empirical_p=(1 + (nl >= obs).sum()) / (1 + len(nl))))
bdf = pd.DataFrame(brows); bdf.to_csv(OUT + 'bedroc_prevalence_null.csv', index=False)
print(bdf[bdf.predictor.isin(['C_ExtraTrees', 'D_ExtraTrees', 'C_Ridge', 'D_Ridge', 'raw_4ALI', 'harmonic_consensus', 'raw_4CV0'])].round(4).to_string())

# ---------- sensitivity scenarios ----------
scen = {}
base_mask = np.ones(len(d), bool)
scen['S0_original_archived_oof'] = dict(mask=base_mask, pmic=d.pMIC.values.astype(float), penz=d.pIC50.values.astype(float), refit=False)
scen['S1_refit_original_endpoints'] = dict(mask=base_mask, pmic=d.pMIC.values.astype(float), penz=d.pIC50.values.astype(float), refit=True)
pm_log = audit.pMIC_log_median.values.astype(float)
scen['S2_pMIC_median_of_logs'] = dict(mask=base_mask, pmic=pm_log, penz=d.pIC50.values.astype(float), refit=True)
ic = audit.pIC50_only.values.astype(float)
scen['S3_IC50_only_enzyme_endpoint'] = dict(mask=~np.isnan(ic), pmic=d.pMIC.values.astype(float), penz=ic, refit=True)
scen['S4_IC50_only_and_pMIC_median_of_logs'] = dict(mask=~np.isnan(ic), pmic=pm_log, penz=ic, refit=True)
unf = audit.pMIC_unflagged_log_median.values.astype(float)
scen['S5_unflagged_MIC_records_median_of_logs'] = dict(mask=(~np.isnan(unf)) & (~np.isnan(ic)), pmic=unf, penz=ic, refit=True)
scen['S6_exclude_MW_gt_700'] = dict(mask=(d.mw.values <= 700), pmic=d.pMIC.values.astype(float), penz=d.pIC50.values.astype(float), refit=True)
scen['S7_unflagged_IC50only_exclude_MW_gt_700'] = dict(mask=(~np.isnan(unf)) & (~np.isnan(ic)) & (d.mw.values <= 700), pmic=unf, penz=ic, refit=True)

srows = []; crow = []
for sname, s in scen.items():
    mask = s['mask']; pmic = s['pmic']; penz = s['penz']
    idx = np.where(mask)[0]
    y_p = pmic[idx]; y_d = (pmic - penz)[idx]
    bl = make_boots(d.bemis_murcko_scaffold.values[idx])
    res = {}
    if not s['refit']:
        for t in ['pMIC', 'delta_pActivity']:
            for m in ['C', 'D']:
                for e in ['Ridge', 'ExtraTrees']:
                    res[(t, m, e)] = d[f'oof_{t}_{MN[m]}_{e}'].values.astype(float)[idx]
    else:
        for t, y in [('pMIC', y_p), ('delta_pActivity', y_d)]:
            for m in ['C', 'D']:
                for e, mk in [('Ridge', ridge_pipe), ('ExtraTrees', et_pipe)]:
                    _, o = refit(mask, np.where(mask, pmic if t == 'pMIC' else pmic - penz, 0.0), FEAT_C if m == 'C' else FEAT_D, mk)
                    res[(t, m, e)] = o
    harm = -d.ensemble_harmonic_rank.values[idx]; raw4ali = -d.vina_4ALI.values[idx]
    # enzyme-informed on this scenario
    g = d.bemis_murcko_scaffold.values[idx].astype(str)
    splits = list(GroupKFold(n_splits=5).split(np.zeros(len(idx)), groups=g))
    inf = {}
    mc = np.full(len(idx), np.nan)
    for tr, te in splits: mc[te] = penz[idx][te] + np.mean((y_p - penz[idx])[tr])
    inf['pEnz_plus_mean_shift'] = mc
    for m in ['C', 'D']:
        X = F[FEAT_C if m == 'C' else FEAT_D].values.astype(float)[idx]
        c = np.full(len(idx), np.nan)
        for tr, te in splits:
            mm = ridge_pipe(); mm.fit(X[tr], (y_p - penz[idx])[tr]); c[te] = mm.predict(X[te])
        inf[f'pEnz_plus_shift_{m}_Ridge'] = penz[idx] + c
    for t, y in [('pMIC', y_p), ('delta_pActivity', y_d)]:
        for m in ['C', 'D']:
            for e in ['Ridge', 'ExtraTrees']:
                p = res[(t, m, e)]; lo, hi = ci(y, p, bl)
                srows.append(dict(scenario=sname, n=len(idx), n_scaffolds=int(pd.Series(d.bemis_murcko_scaffold.values[idx]).nunique()), target=t,
                                  model=m, estimator=e, rho=rho(y, p), ci_lo=lo, ci_hi=hi, R2=r2_score(y, p)))
    for k, p in [('harmonic_consensus', harm), ('raw_4ALI', raw4ali)]:
        lo, hi = ci(y_p, p, bl)
        srows.append(dict(scenario=sname, n=len(idx), n_scaffolds=int(pd.Series(d.bemis_murcko_scaffold.values[idx]).nunique()), target='pMIC', model=k, estimator='unfitted', rho=rho(y_p, p), ci_lo=lo, ci_hi=hi, R2=np.nan))
    for k, p in inf.items():
        lo, hi = ci(y_p, p, bl)
        srows.append(dict(scenario=sname, n=len(idx), n_scaffolds=int(pd.Series(d.bemis_murcko_scaffold.values[idx]).nunique()), target='pMIC', model=k, estimator='Ridge/mean', rho=rho(y_p, p), ci_lo=lo, ci_hi=hi, R2=r2_score(y_p, p)))
    for e in ['Ridge', 'ExtraTrees']:
        dr, lo, hi, pv = delta(y_p, res[('pMIC', 'C', e)], res[('pMIC', 'D', e)], bl)
        crow.append(dict(scenario=sname, n=len(idx), comparison=f'pMIC D vs C ({e})', delta_rho=dr, ci_lo=lo, ci_hi=hi, p=pv))
    dr, lo, hi, pv = delta(y_d, res[('delta_pActivity', 'C', 'Ridge')], res[('delta_pActivity', 'D', 'Ridge')], bl)
    crow.append(dict(scenario=sname, n=len(idx), comparison='delta_pActivity D vs C (Ridge)', delta_rho=dr, ci_lo=lo, ci_hi=hi, p=pv))
    dr, lo, hi, pv = delta(y_d, res[('delta_pActivity', 'C', 'ExtraTrees')], res[('delta_pActivity', 'D', 'Ridge')], bl)
    crow.append(dict(scenario=sname, n=len(idx), comparison='delta_pActivity D Ridge vs C ExtraTrees', delta_rho=dr, ci_lo=lo, ci_hi=hi, p=pv))
    dr, lo, hi, pv = delta(y_p, harm, res[('pMIC', 'D', 'ExtraTrees')], bl)
    crow.append(dict(scenario=sname, n=len(idx), comparison='pMIC D ExtraTrees vs harmonic consensus', delta_rho=dr, ci_lo=lo, ci_hi=hi, p=pv))
    dr, lo, hi, pv = delta(y_p, inf['pEnz_plus_mean_shift'], inf['pEnz_plus_shift_D_Ridge'], bl)
    crow.append(dict(scenario=sname, n=len(idx), comparison='pMIC pEnz+shift(D) vs pEnz+mean shift', delta_rho=dr, ci_lo=lo, ci_hi=hi, p=pv))
    dr, lo, hi, pv = delta(y_p, inf['pEnz_plus_shift_C_Ridge'], inf['pEnz_plus_shift_D_Ridge'], bl)
    crow.append(dict(scenario=sname, n=len(idx), comparison='pMIC pEnz+shift(D) vs pEnz+shift(C)', delta_rho=dr, ci_lo=lo, ci_hi=hi, p=pv))
    print('done', sname, len(idx), flush=True)
sdf = pd.DataFrame(srows); sdf.to_csv(OUT + 'sensitivity_scenarios_metrics.csv', index=False)
cdf = pd.DataFrame(crow); cdf.to_csv(OUT + 'sensitivity_scenarios_comparisons.csv', index=False)
print(sdf.round(3).to_string())
print(cdf.round(3).to_string())
