import json, numpy as np, pandas as pd
from scipy.stats import spearmanr
from sklearn.model_selection import GroupKFold, LeaveOneGroupOut
from sklearn.pipeline import Pipeline
from sklearn.impute import SimpleImputer
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import Ridge
from sklearn.metrics import r2_score, mean_squared_error, mean_absolute_error
B='/workspace/abr-fabi-q1/'; OUT='results/'
oof = pd.read_csv(B+'gate2_abr/gate2_oof_predictions.csv')
feat = pd.read_csv(B+'gate2_abr/gate2_chembl134_abr_features.csv')
enz = pd.read_csv(B+'chembl_fabi_ic50.csv'); mic = pd.read_csv(B+'chembl_sa_mic_records_paired.csv')
audit = pd.read_csv(OUT+'endpoint_audit.csv').set_index('molecule_chembl_id')
FEAT_B = ["vina_4D44", "vina_4ALK", "vina_4CV1", "vina_6YUR", "vina_4ALI", "vina_4CV0", "ensemble_boltzmann_kcal_mol", "ensemble_mean_kcal_mol", "cofactor_pref_nadp_minus_nadph", "best_pose_d_tyr157_OH_A", "best_pose_d_cofactor_A", "best_pose_d_nicotinamide_A", "n_pdbs_steric_clash_dg_gt0"]
FEAT_C = ["MW", "cLogP", "TPSA", "HBD", "HBA", "RotBonds", "Fsp3", "QED", "BertzCT", "LabuteASA", "NPR1", "NPR2", "Globularity", "PBF", "RotBondFrac", "AromaticRings", "est_charge_pH74", "is_acidic", "is_basic", "is_zwitterionic", "is_neutral", "cLogP_over_TPSA", "amphiphilic_proxy"]
FEAT_D = FEAT_B + FEAT_C
ids = list(oof.molecule_chembl_id)
F = feat.set_index('molecule_chembl_id').loc[ids]

# retained records: exact MIC without flags + IC50 enzyme records (same definition as review record_sources)
mx = mic[(mic.molecule_chembl_id.isin(ids)) & (mic.standard_relation.astype(str).str.strip()=='=')].copy()
flag = mx.fabi_overexpr.astype(bool) | mx.resistance_selection.astype(bool) | mx.data_validity_comment.notna()
mx = mx[~flag]
ex = enz[(enz.molecule_chembl_id.isin(ids)) & (enz.standard_type=='IC50')]
rec = pd.concat([mx[['molecule_chembl_id','document_chembl_id']], ex[['molecule_chembl_id','document_chembl_id']]])
docs_of = rec.groupby('molecule_chembl_id').document_chembl_id.apply(lambda s: sorted(set(s)))
fold = oof.set_index('molecule_chembl_id').fold
from collections import defaultdict
df_ = defaultdict(set)
for m, ds in docs_of.items():
    for dd in ds: df_[dd].add(fold[m])
summary = dict(retained_records=int(len(rec)), retained_mic=int(len(mx)), retained_ic50=int(len(ex)),
    documents=len(df_), documents_spanning_multiple_scaffold_folds=int(sum(len(v)>1 for v in df_.values())),
    compounds_single_document=int((docs_of.apply(len)==1).sum()))
single = [m for m in ids if m in docs_of.index and len(docs_of[m])==1 and not pd.isna(audit.loc[m, 'pIC50_only'])]
doc = {m: docs_of[m][0] for m in single}
summary['single_document_compounds'] = len(single)
summary['documents_in_single_document_subset'] = len(set(doc.values()))

sub = pd.DataFrame({'molecule_chembl_id': single})
sub['document'] = sub.molecule_chembl_id.map(doc)
sub['scaffold'] = oof.set_index('molecule_chembl_id').loc[single].bemis_murcko_scaffold.values
sub['pIC50_only'] = audit.loc[single].pIC50_only.values
sub['pMIC'] = audit.loc[single].pMIC_unflagged_log_median.values
sub['pEnz'] = audit.loc[single].pEnz.values
assert sub.pIC50_only.notna().all() and sub.pMIC.notna().all()
# scaffold overlap check between documents
ov = 0
for dd in sub.document.unique():
    a = set(sub[sub.document==dd].scaffold); b = set(sub[sub.document!=dd].scaffold); ov += len(a & b)
summary['scaffold_overlaps_between_heldout_document_and_training'] = ov
X = {k: F.loc[single, cols].values.astype(float) for k, cols in [('C', FEAT_C), ('D', FEAT_D)]}
y = sub.pMIC.values.astype(float); e = sub.pIC50_only.values.astype(float)
groups = sub.document.values
ALPHAS = np.logspace(-2, 6, 33)

def fit_ridge_grouped(Xm, ym, g):
    """choose alpha by inner GroupKFold on document, refit imputation/scaling inside inner folds"""
    ug = np.unique(g); k = min(4, len(ug))
    best, ba = np.inf, ALPHAS[0]
    inner = list(GroupKFold(n_splits=k).split(Xm, groups=g))
    for a in ALPHAS:
        errs = []
        for tr, te in inner:
            imp = SimpleImputer(strategy='median').fit(Xm[tr]); sc = StandardScaler().fit(imp.transform(Xm[tr]))
            r = Ridge(alpha=a).fit(sc.transform(imp.transform(Xm[tr])), ym[tr])
            errs.append(np.mean((r.predict(sc.transform(imp.transform(Xm[te]))) - ym[te])**2))
        if np.mean(errs) < best - 1e-12: best, ba = np.mean(errs), a
    imp = SimpleImputer(strategy='median').fit(Xm); sc = StandardScaler().fit(imp.transform(Xm))
    r = Ridge(alpha=ba).fit(sc.transform(imp.transform(Xm)), ym)
    return (imp, sc, r), ba

def predict(model, Xm):
    imp, sc, r = model
    return r.predict(sc.transform(imp.transform(Xm)))

preds = {k: np.full(len(sub), np.nan) for k in ['E', 'E_C', 'E_D', 'offset_mean', 'offset_C', 'offset_D']}
alphas = []
logo = LeaveOneGroupOut()
for tr, te in logo.split(y, groups=groups):
    m, a = fit_ridge_grouped(e[tr, None], y[tr], groups[tr]); preds['E'][te] = predict(m, e[te, None]); alphas.append(('E', groups[te][0], a))
    for s in ['C', 'D']:
        Xe = np.column_stack([e, X[s]])
        m, a = fit_ridge_grouped(Xe[tr], y[tr], groups[tr]); preds['E_'+s][te] = predict(m, Xe[te]); alphas.append(('E_'+s, groups[te][0], a))
        gap = y - e
        m, a = fit_ridge_grouped(X[s][tr], gap[tr], groups[tr]); preds['offset_'+s][te] = e[te] + predict(m, X[s][te]); alphas.append(('offset_'+s, groups[te][0], a))
    preds['offset_mean'][te] = e[te] + np.mean((y - e)[tr])
sub_out = sub.copy()
for k, v in preds.items(): sub_out['pred_'+k] = v
sub_out.to_csv(OUT+'lodo_predictions.csv', index=False)
rows = []
for k, v in preds.items():
    rows.append(dict(model=k, n=len(y), rho=spearmanr(y, v)[0], R2=r2_score(y, v), RMSE=float(np.sqrt(mean_squared_error(y, v))), MAE=float(mean_absolute_error(y, v))))
ldf = pd.DataFrame(rows); ldf.to_csv(OUT+'lodo_metrics.csv', index=False)
print(ldf.round(3).to_string())
# document-cluster bootstrap comparisons
ud = np.unique(groups); by = {g: np.where(groups==g)[0] for g in ud}
rng = np.random.default_rng(42)
bl = [np.concatenate([by[g] for g in rng.choice(ud, len(ud), replace=True)]) for _ in range(5000)]
def dcmp(b, n):
    v = []
    for ix in bl:
        if len(np.unique(y[ix])) < 3: continue
        v.append(spearmanr(y[ix], preds[n][ix])[0] - spearmanr(y[ix], preds[b][ix])[0])
    v = np.array(v); lo, hi = np.percentile(v, [2.5, 97.5])
    return dict(baseline=b, model=n, delta_rho=float(spearmanr(y, preds[n])[0]-spearmanr(y, preds[b])[0]), ci_lo=float(lo), ci_hi=float(hi), p=float(min(1, 2*min((v<=0).mean(), (v>=0).mean()))),
                delta_MAE=float(mean_absolute_error(y, preds[n]) - mean_absolute_error(y, preds[b])))
cm = pd.DataFrame([dcmp('E_C', 'E_D'), dcmp('offset_mean', 'offset_D'), dcmp('offset_C', 'offset_D'), dcmp('offset_mean', 'offset_C'), dcmp('E', 'offset_mean')])
cm.to_csv(OUT+'lodo_comparisons.csv', index=False)
print(cm.round(3).to_string())
# per-document MAE
per = []
for g in ud:
    ix = groups==g
    per.append(dict(document=g, n=int(ix.sum()), **{k: float(mean_absolute_error(y[ix], v[ix])) for k, v in preds.items()}))
pd.DataFrame(per).to_csv(OUT+'lodo_per_document.csv', index=False)
print(pd.DataFrame(per).round(3).to_string())
pd.DataFrame(alphas, columns=['model','heldout_document','alpha']).to_csv(OUT+'lodo_selected_alphas.csv', index=False)
json.dump(summary, open(OUT+'lodo_summary.json','w'), indent=1)
print(summary)
