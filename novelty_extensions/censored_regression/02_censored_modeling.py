"""Extension #2 step 2: censored-aware modeling of pMIC on all 184 paired ChEMBL compounds
(134 exact + 46 MIC right-censored '>' + 4 MIC left-censored '<=') under 5-fold Bemis-Murcko
scaffold CV, compared with exact-only n=134 modeling.

Models (all evaluated as predicted pMIC, higher = more active):
  unfitted: raw R+ 4CV0, raw R+ 4ALI, R+ Boltzmann ensemble, unfitted harmonic-rank consensus, pEnz
  fitted (scaffold CV, inner scaffold-grouped selection of regularisation):
    Ridge-Tobit (Gaussian AFT / Tobit log-likelihood with L2 penalty) for A, B, C, D
    Cox PH (L2) and gradient-boosted Cox (scikit-survival) for A, B, C, D  [MIC right-censoring;
        the 4 MIC-left-censored compounds enter Cox training as events at their bound]
    naive bound-as-exact Ridge for B, C, D (treats censored bounds as exact values)
    pEnz + learned shift (Ridge-Tobit on residual), pEnz + training mean shift
Metrics: censoring-aware concordance (interval-concordance generalising Harrell's C),
  censored-aware ROC-AUC at MIC <= 8 ug/mL, scaffold-cluster bootstrap 95% CIs (5,000)."""
import json, warnings
import numpy as np
import pandas as pd
from scipy.stats import norm, spearmanr
from scipy.optimize import minimize
from sklearn.model_selection import GroupKFold
from sklearn.impute import SimpleImputer
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import RidgeCV
from sklearn.metrics import roc_auc_score
from sksurv.linear_model import CoxPHSurvivalAnalysis
from sksurv.ensemble import GradientBoostingSurvivalAnalysis

warnings.filterwarnings("ignore")
B = "/workspace/abr-fabi-q1"
OUT = f"{B}/novelty_extensions/censored_regression"
NB = 5000; SEED = 42

FEAT_A = ["vina_4CV0"]
FEAT_B = ["vina_4D44", "vina_4ALK", "vina_4CV1", "vina_6YUR", "vina_4ALI", "vina_4CV0",
          "ensemble_boltzmann_kcal_mol", "ensemble_mean_kcal_mol", "cofactor_pref_nadp_minus_nadph",
          "best_pose_d_tyr157_OH_A", "best_pose_d_cofactor_A", "best_pose_d_nicotinamide_A", "n_pdbs_steric_clash_dg_gt0"]
FEAT_C = ["MW", "cLogP", "TPSA", "HBD", "HBA", "RotBonds", "Fsp3", "QED", "BertzCT", "LabuteASA",
          "NPR1", "NPR2", "Globularity", "PBF", "RotBondFrac", "AromaticRings", "est_charge_pH74",
          "is_acidic", "is_basic", "is_zwitterionic", "is_neutral", "cLogP_over_TPSA", "amphiphilic_proxy"]
FEAT_D = FEAT_B + FEAT_C
SETS = {"A": FEAT_A, "B": FEAT_B, "C": FEAT_C, "D": FEAT_D}

d = pd.read_csv(f"{OUT}/features_184_with_censoring.csv")
assert len(d) == 184
d["exact"] = d.censor_type == "exact"
d["mic_right_cens"] = d.censor_type.str.startswith("right")   # MIC > X  -> pMIC <= bound
d["mic_left_cens"] = d.censor_type.str.startswith("left")     # MIC <= X -> pMIC >= bound
# activity label at MIC <= 8 ug/mL (determinable for every compound here)
lab = []
for _, r in d.iterrows():
    if r.exact:
        lab.append(int(r.bound_ug_mL <= 8.0))
    elif r.mic_right_cens:
        assert r.bound_ug_mL > 8.0
        lab.append(0)
    else:
        assert r.bound_ug_mL <= 8.0
        lab.append(1)
d["active_le8"] = lab
groups_all = d.bemis_murcko_scaffold.astype(str).values

# ---------------- Ridge-Tobit ----------------
class RidgeTobit:
    """Gaussian censored regression (Tobit / Gaussian AFT) with L2 penalty on slopes.
    censor code: 0 exact, -1 left-censored on y (y <= bound), +1 right-censored on y (y >= bound)."""
    def __init__(self, alpha=1.0):
        self.alpha = alpha
    def _nll(self, theta, X, y, c):
        p = X.shape[1]
        b0 = theta[0]; b = theta[1:1+p]; ls = theta[-1]; s = np.exp(ls)
        mu = b0 + X @ b
        z = (y - mu) / s
        ll = np.where(c == 0, norm.logpdf(z) - ls, 0.0)
        ll = np.where(c == -1, norm.logcdf(z), ll)
        ll = np.where(c == 1, norm.logsf(z), ll)
        return -np.sum(ll) + 0.5 * self.alpha * np.sum(b ** 2)
    def fit(self, X, y, c):
        ex = c == 0
        b0 = float(np.mean(y[ex])) if ex.any() else float(np.mean(y))
        s0 = float(np.std(y[ex])) if ex.any() else float(np.std(y))
        theta0 = np.concatenate([[b0], np.zeros(X.shape[1]), [np.log(max(s0, 1e-2))]])
        best = None
        for t0 in (theta0,):
            res = minimize(self._nll, t0, args=(X, y, c), method="L-BFGS-B")
            if best is None or res.fun < best.fun:
                best = res
        self.theta_ = best.x; self.success_ = bool(best.success)
        return self
    def predict(self, X):
        return self.theta_[0] + X @ self.theta_[1:-1]

def prep_fit(Xtr, Xte):
    imp = SimpleImputer(strategy="median").fit(Xtr)
    sc = StandardScaler().fit(imp.transform(Xtr))
    return sc.transform(imp.transform(Xtr)), sc.transform(imp.transform(Xte))

def inner_splits(groups, k=4):
    k = min(k, len(np.unique(groups)))
    return list(GroupKFold(n_splits=k).split(np.zeros(len(groups)), groups=groups))

ALPHAS = np.logspace(-2, 4, 13)
COX_ALPHAS = np.logspace(-3, 3, 13)

def fit_tobit_cv(X, y, c, groups, splits, offset=None):
    """offset: optional known additive term (pEnz); model is fitted on y - offset."""
    oof = np.full(len(y), np.nan); chosen = []
    yy = y if offset is None else y - offset
    for tr, te in splits:
        best_a, best_ll = None, -np.inf
        for a in ALPHAS:
            lls = []
            for itr, iva in inner_splits(groups[tr]):
                Xa, Xb = prep_fit(X[tr][itr], X[tr][iva])
                m = RidgeTobit(alpha=a).fit(Xa, yy[tr][itr], c[tr][itr])
                lls.append(-m._nll(m.theta_, Xb, yy[tr][iva], c[tr][iva]) + 0.5 * a * np.sum(m.theta_[1:-1] ** 2))
            mll = np.mean(lls)
            if mll > best_ll:
                best_ll, best_a = mll, a
        Xa, Xb = prep_fit(X[tr], X[te])
        m = RidgeTobit(alpha=best_a).fit(Xa, yy[tr], c[tr])
        oof[te] = m.predict(Xb)
        chosen.append(float(best_a))
    if offset is not None:
        oof = oof + offset
    return oof, chosen

def surv_y(dsub):
    """scikit-survival target on MIC (ug/mL): event=True for exact; MIC '>' -> right-censored;
    MIC '<=' -> treated as event at bound (only 4 compounds)."""
    ev = ~dsub.mic_right_cens.values
    return np.array([(bool(e), float(t)) for e, t in zip(ev, dsub.bound_ug_mL.values)], dtype=[("event", bool), ("time", float)])

def c_index_surv(yv, risk):
    from sksurv.metrics import concordance_index_censored
    try:
        return concordance_index_censored(yv["event"], yv["time"], risk)[0]
    except Exception:
        return np.nan

def fit_cox_cv(X, dsub, groups, splits, kind="coxph"):
    oof = np.full(len(dsub), np.nan); chosen = []
    Y = surv_y(dsub)
    for tr, te in splits:
        best_a, best_c = None, -np.inf
        grid = COX_ALPHAS if kind == "coxph" else [0.05, 0.1]
        for a in grid:
            cs = []
            for itr, iva in inner_splits(groups[tr]):
                Xa, Xb = prep_fit(X[tr][itr], X[tr][iva])
                try:
                    if kind == "coxph":
                        m = CoxPHSurvivalAnalysis(alpha=a).fit(Xa, Y[tr][itr])
                    else:
                        m = GradientBoostingSurvivalAnalysis(loss="coxph", learning_rate=a, n_estimators=200, max_depth=2, random_state=SEED).fit(Xa, Y[tr][itr])
                    cs.append(c_index_surv(Y[tr][iva], m.predict(Xb)))
                except Exception:
                    cs.append(np.nan)
            mc = np.nanmean(cs) if np.isfinite(cs).any() else -np.inf
            if mc > best_c:
                best_c, best_a = mc, a
        Xa, Xb = prep_fit(X[tr], X[te])
        if kind == "coxph":
            m = CoxPHSurvivalAnalysis(alpha=best_a).fit(Xa, Y[tr])
        else:
            m = GradientBoostingSurvivalAnalysis(loss="coxph", learning_rate=best_a, n_estimators=200, max_depth=2, random_state=SEED).fit(Xa, Y[tr])
        # risk = higher hazard = smaller MIC = higher pMIC; use risk directly as activity score
        oof[te] = m.predict(Xb)
        chosen.append(float(best_a))
    return oof, chosen

def fit_ridge_naive(X, y, splits):
    oof = np.full(len(y), np.nan)
    for tr, te in splits:
        Xa, Xb = prep_fit(X[tr], X[te])
        m = RidgeCV(alphas=np.logspace(-2, 4, 49)).fit(Xa, y[tr])
        oof[te] = m.predict(Xb)
    return oof

# ---------------- metrics ----------------
def interval_concordance(lo, hi, exact, pred):
    """Censoring-aware concordance generalising Harrell's C.
    Each observation has a latent pMIC in [lo, hi]; exact -> lo == hi.
    Pair (i, j) comparable if hi_i < lo_j (i definitely less active) or hi_j < lo_i."""
    n = len(pred); conc = 0.0; comp = 0
    for i in range(n):
        for j in range(i + 1, n):
            if hi[i] < lo[j]:
                s = 1  # j more active: concordant when pred[j] > pred[i] (sign fixed)
            elif hi[j] < lo[i]:
                s = -1  # i more active: concordant when pred[j] < pred[i]
            else:
                continue
            comp += 1
            dp = pred[j] - pred[i]
            if dp == 0:
                conc += 0.5
            elif np.sign(dp) == s:
                conc += 1
    return conc / comp if comp else np.nan, comp

def bounds(dsub):
    y = dsub.pMIC_obs.values.astype(float)
    lo = y.copy(); hi = y.copy()
    lo[dsub.mic_right_cens.values] = -np.inf   # pMIC <= bound
    hi[dsub.mic_left_cens.values] = np.inf     # pMIC >= bound
    return lo, hi

def cluster_boots(scaffolds, nb=NB, seed=SEED):
    scaf = np.asarray(scaffolds).astype(str); uniq = np.unique(scaf)
    by = {s: np.where(scaf == s)[0] for s in uniq}
    rng = np.random.default_rng(seed)
    return [np.concatenate([by[s] for s in rng.choice(uniq, len(uniq), replace=True)]) for _ in range(nb)]

def run_cohort(dsub, tag, do_gb=True):
    groups = dsub.bemis_murcko_scaffold.astype(str).values
    splits = list(GroupKFold(n_splits=5).split(np.zeros(len(dsub)), groups=groups))
    for tr, te in splits:
        assert not (set(groups[tr]) & set(groups[te]))
    c = np.zeros(len(dsub), int)
    c[dsub.mic_right_cens.values] = -1
    c[dsub.mic_left_cens.values] = 1
    y = dsub.pMIC_obs.values.astype(float)
    P = {}; chosen = {}
    P["raw_Rplus_4CV0"] = -dsub.vina_4CV0.values
    P["raw_Rplus_4ALI"] = -dsub.vina_4ALI.values
    P["raw_Rplus_boltzmann"] = -dsub.ensemble_boltzmann_kcal_mol.values
    P["harmonic_rank_consensus"] = -dsub.ensemble_harmonic_rank.values
    P["pEnz"] = dsub.pEnz.values.astype(float)
    for s, feats in SETS.items():
        X = dsub[feats].values.astype(float)
        P[f"Tobit_{s}"], chosen[f"Tobit_{s}"] = fit_tobit_cv(X, y, c, groups, splits)
        P[f"CoxPH_{s}"], chosen[f"CoxPH_{s}"] = fit_cox_cv(X, dsub, groups, splits, "coxph")
        if do_gb:
            P[f"CoxGB_{s}"], chosen[f"CoxGB_{s}"] = fit_cox_cv(X, dsub, groups, splits, "gb")
        if s != "A":
            P[f"NaiveBoundRidge_{s}"] = fit_ridge_naive(X, y, splits)
    penz = dsub.pEnz.values.astype(float)
    ms = np.full(len(dsub), np.nan)
    for tr, te in splits:
        ex = tr[dsub.exact.values[tr]]
        ms[te] = penz[te] + np.mean(y[ex] - penz[ex])
    P["pEnz_plus_train_mean_shift"] = ms
    for s in ["C", "D"]:
        X = dsub[SETS[s]].values.astype(float)
        o, ch = fit_tobit_cv(X, y, c, groups, splits, offset=penz)
        P[f"pEnz_plus_Tobit_shift_{s}"] = o; chosen[f"pEnz_plus_Tobit_shift_{s}"] = ch
    return P, chosen, splits

results = {}
preds_store = {}
for tag, dsub in [("n184_all", d.reset_index(drop=True)), ("n134_exact", d[d.exact].reset_index(drop=True))]:
    P, chosen, splits = run_cohort(dsub, tag)
    results[tag] = dict(P=P, chosen=chosen, d=dsub)
    print(tag, "done", flush=True)

rows = []
boot_cache = {}
for tag, R in results.items():
    dsub = R["d"]
    lo, hi = bounds(dsub)
    lab_ = dsub.active_le8.values
    boots = cluster_boots(dsub.bemis_murcko_scaffold.values)
    boot_cache[tag] = boots
    for k, p in R["P"].items():
        C, ncomp = interval_concordance(lo, hi, dsub.exact.values, p)
        auc = roc_auc_score(lab_, p)
        Cb, Ab = [], []
        for ix in boots:
            Cb.append(interval_concordance(lo[ix], hi[ix], None, p[ix])[0])
            if len(set(lab_[ix])) == 2:
                Ab.append(roc_auc_score(lab_[ix], p[ix]))
        rho_exact = spearmanr(dsub.pMIC_obs.values[dsub.exact.values], p[dsub.exact.values])[0]
        rows.append(dict(cohort=tag, predictor=k, n=len(dsub), n_active_le8=int(lab_.sum()),
                         c_index=round(C, 4), c_ci_lo=round(float(np.nanpercentile(Cb, 2.5)), 4), c_ci_hi=round(float(np.nanpercentile(Cb, 97.5)), 4),
                         n_comparable_pairs=ncomp,
                         auc_mic_le8=round(float(auc), 4), auc_ci_lo=round(float(np.percentile(Ab, 2.5)), 4), auc_ci_hi=round(float(np.percentile(Ab, 97.5)), 4),
                         spearman_vs_observed_pMIC_exact_subset=round(float(rho_exact), 4),
                         inner_selected=json.dumps(R["chosen"].get(k))))
met = pd.DataFrame(rows)
met.to_csv(f"{OUT}/censored_cv_metrics.csv", index=False)
for tag, R in results.items():
    pd.DataFrame({"molecule_chembl_id": R["d"].molecule_chembl_id, "scaffold": R["d"].bemis_murcko_scaffold,
                  "censor_type": R["d"].censor_type, "pMIC_obs": R["d"].pMIC_obs, "active_le8": R["d"].active_le8, **R["P"]}).to_csv(
        f"{OUT}/oof_predictions_{tag}.csv", index=False)

# paired comparisons
comps = []
pairs = [("D vs C (Tobit)", "Tobit_C", "Tobit_D"), ("D vs C (CoxPH)", "CoxPH_C", "CoxPH_D"), ("D vs C (CoxGB)", "CoxGB_C", "CoxGB_D"),
         ("D vs C (naive bound Ridge)", "NaiveBoundRidge_C", "NaiveBoundRidge_D"),
         ("Tobit D vs raw R+ 4CV0", "raw_Rplus_4CV0", "Tobit_D"), ("CoxPH D vs raw R+ 4CV0", "raw_Rplus_4CV0", "CoxPH_D"),
         ("Tobit D vs harmonic consensus", "harmonic_rank_consensus", "Tobit_D"), ("CoxPH D vs harmonic consensus", "harmonic_rank_consensus", "CoxPH_D"),
         ("Tobit C vs harmonic consensus", "harmonic_rank_consensus", "Tobit_C"),
         ("harmonic consensus vs raw R+ 4CV0", "raw_Rplus_4CV0", "harmonic_rank_consensus"),
         ("Tobit B vs raw R+ 4CV0", "raw_Rplus_4CV0", "Tobit_B"),
         ("pEnz+Tobit shift D vs pEnz+mean shift", "pEnz_plus_train_mean_shift", "pEnz_plus_Tobit_shift_D"),
         ("pEnz+Tobit shift D vs pEnz+Tobit shift C", "pEnz_plus_Tobit_shift_C", "pEnz_plus_Tobit_shift_D"),
         ("pEnz vs harmonic consensus", "harmonic_rank_consensus", "pEnz"),
         ("Tobit D vs pEnz", "pEnz", "Tobit_D")]
for tag, R in results.items():
    dsub = R["d"]; lo, hi = bounds(dsub); lab_ = dsub.active_le8.values; boots = boot_cache[tag]
    for label, base, new in pairs:
        if base not in R["P"] or new not in R["P"]:
            continue
        pb, pn = R["P"][base], R["P"][new]
        c0 = interval_concordance(lo, hi, None, pn)[0] - interval_concordance(lo, hi, None, pb)[0]
        a0 = roc_auc_score(lab_, pn) - roc_auc_score(lab_, pb)
        dc, da = [], []
        for ix in boots:
            dc.append(interval_concordance(lo[ix], hi[ix], None, pn[ix])[0] - interval_concordance(lo[ix], hi[ix], None, pb[ix])[0])
            if len(set(lab_[ix])) == 2:
                da.append(roc_auc_score(lab_[ix], pn[ix]) - roc_auc_score(lab_[ix], pb[ix]))
        dc = np.array(dc); da = np.array(da)
        comps.append(dict(cohort=tag, comparison=label, baseline=base, model=new,
                          delta_c=round(float(c0), 4), dc_lo=round(float(np.nanpercentile(dc, 2.5)), 4), dc_hi=round(float(np.nanpercentile(dc, 97.5)), 4),
                          p_dc=round(float(min(1, 2 * min((dc <= 0).mean(), (dc >= 0).mean()))), 4),
                          delta_auc=round(float(a0), 4), da_lo=round(float(np.percentile(da, 2.5)), 4), da_hi=round(float(np.percentile(da, 97.5)), 4),
                          p_da=round(float(min(1, 2 * min((da <= 0).mean(), (da >= 0).mean()))), 4)))
pd.DataFrame(comps).to_csv(f"{OUT}/censored_paired_comparisons.csv", index=False)

pd.set_option("display.width", 250); pd.set_option("display.max_columns", 30); pd.set_option("display.max_rows", 200)
print(met.drop(columns=["inner_selected"]).to_string())
print(pd.DataFrame(comps).to_string())
