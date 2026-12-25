"""Fast vectorized censoring-aware C-index (fixed sign: higher pred = higher pMIC = more active),
ROC-AUC (MIC <= 8 ug/mL), and 5,000 scaffold-cluster bootstrap CIs + paired comparisons
from saved OOF predictions (n=184 all and n=134 exact)."""
import json
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.metrics import roc_auc_score

OUT = "/workspace/abr-fabi-q1/novelty_extensions/censored_regression"
NB = 5000
SEED = 42

feat = pd.read_csv(f"{OUT}/features_184_with_censoring.csv").set_index("molecule_chembl_id")

def get_bounds(df):
    y = df["pMIC_obs"].values.astype(float)
    s = df["censor_type"].astype(str)
    lo = y.copy(); hi = y.copy()
    lo[s.str.startswith("right").values] = -np.inf  # MIC > X  => pMIC <= bound
    hi[s.str.startswith("left").values] = np.inf    # MIC <= X => pMIC >= bound
    return lo, hi

def fast_interval_c(lo, hi, pred):
    """Vectorized interval concordance: pair (i, j) with hi[i] < lo[j] means j is strictly
    more active (higher pMIC) than i, so concordant when pred[j] > pred[i]."""
    # Matrix M[i, j] = True iff hi[i] < lo[j] (j strictly more active than i)
    M = hi[:, None] < lo[None, :]
    n_comp = int(M.sum())
    if n_comp == 0:
        return np.nan, 0
    dp = pred[None, :] - pred[:, None]
    conc = np.sum((dp > 0) & M) + 0.5 * np.sum((dp == 0) & M)
    return float(conc / n_comp), n_comp

def cluster_boots(scaffolds, nb=NB, seed=SEED):
    scaf = np.asarray(scaffolds).astype(str)
    uniq = np.unique(scaf)
    by = {s: np.where(scaf == s)[0] for s in uniq}
    rng = np.random.default_rng(seed)
    return [np.concatenate([by[s] for s in rng.choice(uniq, len(uniq), replace=True)]) for _ in range(nb)]

pairs = [
    ("D vs C (Tobit)", "Tobit_C", "Tobit_D"),
    ("D vs C (CoxPH)", "CoxPH_C", "CoxPH_D"),
    ("D vs C (CoxGB)", "CoxGB_C", "CoxGB_D"),
    ("D vs C (naive bound Ridge)", "NaiveBoundRidge_C", "NaiveBoundRidge_D"),
    ("Tobit D vs raw R+ 4CV0", "raw_Rplus_4CV0", "Tobit_D"),
    ("CoxPH D vs raw R+ 4CV0", "raw_Rplus_4CV0", "CoxPH_D"),
    ("CoxGB D vs raw R+ 4CV0", "raw_Rplus_4CV0", "CoxGB_D"),
    ("Tobit D vs harmonic consensus", "harmonic_rank_consensus", "Tobit_D"),
    ("CoxGB D vs harmonic consensus", "harmonic_rank_consensus", "CoxGB_D"),
    ("harmonic consensus vs raw R+ 4CV0", "raw_Rplus_4CV0", "harmonic_rank_consensus"),
    ("pEnz+Tobit shift D vs pEnz+mean shift", "pEnz_plus_train_mean_shift", "pEnz_plus_Tobit_shift_D"),
    ("pEnz+Tobit shift D vs pEnz+Tobit shift C", "pEnz_plus_Tobit_shift_C", "pEnz_plus_Tobit_shift_D"),
    ("pEnz vs harmonic consensus", "harmonic_rank_consensus", "pEnz"),
    ("CoxGB D vs pEnz", "pEnz", "CoxGB_D"),
]

meta_cols = {"molecule_chembl_id", "scaffold", "censor_type", "pMIC_obs", "active_le8"}
rows = []
comps = []

for tag in ["n184_all", "n134_exact"]:
    oof = pd.read_csv(f"{OUT}/oof_predictions_{tag}.csv")
    lo, hi = get_bounds(oof)
    lab = oof["active_le8"].values.astype(int)
    exact_mask = (oof["censor_type"] == "exact").values
    boots = cluster_boots(oof["scaffold"].values)
    preds = [c for c in oof.columns if c not in meta_cols]

    # Precompute full comparison matrix M once
    M_full = hi[:, None] < lo[None, :]
    c_boot_map = {}
    a_boot_map = {}

    for k in preds:
        p = oof[k].values.astype(float)
        c0, ncomp = fast_interval_c(lo, hi, p)
        auc0 = float(roc_auc_score(lab, p))
        rho_ex = float(spearmanr(oof["pMIC_obs"].values[exact_mask], p[exact_mask])[0])

        # Precompute pairwise sign matrix for this predictor once!
        dp_sign = (p[None, :] > p[:, None]).astype(np.float32) + 0.5 * (p[None, :] == p[:, None]).astype(np.float32)
        conc_mat = (M_full * dp_sign)
        M_f32 = M_full.astype(np.float32)

        cb = np.empty(NB, dtype=np.float64)
        ab = np.empty(NB, dtype=np.float64)
        for bi, ix in enumerate(boots):
            sub_m = M_f32[np.ix_(ix, ix)]
            denom = sub_m.sum()
            cb[bi] = (conc_mat[np.ix_(ix, ix)].sum() / denom) if denom > 0 else np.nan
            l_ix = lab[ix]
            ab[bi] = roc_auc_score(l_ix, p[ix]) if (l_ix.min() != l_ix.max()) else np.nan

        c_boot_map[k] = cb
        a_boot_map[k] = ab
        rows.append(dict(
            cohort=tag, predictor=k, n=len(oof), n_active_le8=int(lab.sum()),
            c_index=round(c0, 4),
            c_ci_lo=round(float(np.nanpercentile(cb, 2.5)), 4),
            c_ci_hi=round(float(np.nanpercentile(cb, 97.5)), 4),
            n_comparable_pairs=ncomp,
            auc_mic_le8=round(auc0, 4),
            auc_ci_lo=round(float(np.nanpercentile(ab, 2.5)), 4),
            auc_ci_hi=round(float(np.nanpercentile(ab, 97.5)), 4),
            spearman_vs_observed_pMIC_exact_subset=round(rho_ex, 4),
        ))

    for label, base, new in pairs:
        if base not in c_boot_map or new not in c_boot_map:
            continue
        pb, pn = oof[base].values.astype(float), oof[new].values.astype(float)
        c0 = fast_interval_c(lo, hi, pn)[0] - fast_interval_c(lo, hi, pb)[0]
        a0 = roc_auc_score(lab, pn) - roc_auc_score(lab, pb)
        dc = c_boot_map[new] - c_boot_map[base]
        da = a_boot_map[new] - a_boot_map[base]
        dc = dc[np.isfinite(dc)]; da = da[np.isfinite(da)]
        comps.append(dict(
            cohort=tag, comparison=label, baseline=base, model=new,
            delta_c=round(float(c0), 4),
            dc_lo=round(float(np.percentile(dc, 2.5)), 4),
            dc_hi=round(float(np.percentile(dc, 97.5)), 4),
            p_dc=round(float(min(1.0, 2 * min((dc <= 0).mean(), (dc >= 0).mean()))), 4),
            delta_auc=round(float(a0), 4),
            da_lo=round(float(np.percentile(da, 2.5)), 4),
            da_hi=round(float(np.percentile(da, 97.5)), 4),
            p_da=round(float(min(1.0, 2 * min((da <= 0).mean(), (da >= 0).mean()))), 4),
        ))

met = pd.DataFrame(rows)
cmp_df = pd.DataFrame(comps)
met.to_csv(f"{OUT}/censored_cv_metrics_verified.csv", index=False)
cmp_df.to_csv(f"{OUT}/censored_paired_comparisons_verified.csv", index=False)
pd.set_option("display.width", 260); pd.set_option("display.max_columns", 20); pd.set_option("display.max_rows", 100)
print("=== VERIFIED CENSORED METRICS ===")
print(met.to_string(index=False))
print("\n=== VERIFIED PAIRED COMPARISONS ===")
print(cmp_df.to_string(index=False))
