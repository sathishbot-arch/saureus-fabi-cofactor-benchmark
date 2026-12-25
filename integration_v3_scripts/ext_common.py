"""Verified numbers for novelty extensions #1-#3, loaded only from verified CSV/JSON files."""
import json
import pandas as pd

NX = "/workspace/abr-fabi-q1/novelty_extensions"
MINUS = "−"

def f3(x, sign=False):
    x = float(x); s = f"{abs(x):.3f}"
    if x < 0: return MINUS + s
    return ("+" + s) if sign else s

def f2(x, sign=False):
    x = float(x); s = f"{abs(x):.2f}"
    if x < 0: return MINUS + s
    return ("+" + s) if sign else s

from decimal import Decimal, ROUND_HALF_UP
def r3(x):
    q = Decimal(str(float(x))).quantize(Decimal("0.001"), rounding=ROUND_HALF_UP)
    s = f"{abs(q):.3f}"
    return (MINUS + s) if q < 0 else s

def fpv(p):
    p = float(p)
    if p == 0:
        return "< 0.0002"
    if p < 0.0001:
        m, e = f"{p:.2e}".split("e")
        sup = "".join({"0": "⁰", "1": "¹", "2": "²", "3": "³", "4": "⁴", "5": "⁵", "6": "⁶", "7": "⁷", "8": "⁸", "9": "⁹", "-": "⁻"}[c] for c in str(int(e)))
        return f"{m} × 10{sup}"
    if p < 0.1:
        return f"{p:.4f}"
    return f"{p:.2f}"

def load():
    d = {}
    # Extension 1
    d["maps"] = pd.read_csv(f"{NX}/redox_swap/vina_map_comparison_native_vs_redoxswap.csv")
    d["redock"] = pd.read_csv(f"{NX}/redox_swap/redocking_native_vs_redoxswap.csv")
    pw = pd.read_csv(f"{NX}/redox_swap/paired_wilcoxon_native_vs_redoxswap.csv")
    d["pw"] = pw
    d["ctx"] = pw[pw.comparison.str.startswith("Context")].iloc[0]
    d["pool"] = pw[pw.comparison.str.startswith("Pooled same-backbone")].iloc[0]
    d["rho1"] = pd.read_csv(f"{NX}/redox_swap/scaffold_cluster_bootstrap_rho_native_vs_redoxswap.csv")
    d["sum1"] = json.load(open(f"{NX}/redox_swap/redoxswap_screen_summary.json"))
    d["ext1"] = pd.read_csv(f"{NX}/redox_swap/external5_native_vs_redoxswap.csv")
    d["raudit"] = pd.read_csv(f"{NX}/receptors_redox_swap/redox_swap_receptor_audit.csv")
    # Extension 2 (verified only)
    d["aud2"] = json.load(open(f"{NX}/censored_regression/censored_audit_summary.json"))
    d["met2"] = pd.read_csv(f"{NX}/censored_regression/censored_cv_metrics_verified.csv")
    d["cmp2"] = pd.read_csv(f"{NX}/censored_regression/censored_paired_comparisons_verified.csv")
    # Extension 3
    d["det"] = pd.read_csv(f"{NX}/cofactor_detector/delta_score_cof_detection_performance.csv")
    d["bypdb"] = pd.read_csv(f"{NX}/cofactor_detector/delta_score_cof_by_pdb_summary.csv")
    d["ext3"] = pd.read_csv(f"{NX}/cofactor_detector/external5_delta_score_cof_compound.csv")
    return d

D = load()

def M2(cohort, pred):
    h = D["met2"][(D["met2"].cohort == cohort) & (D["met2"].predictor == pred)]
    assert len(h) == 1, (cohort, pred)
    return h.iloc[0]

def C2(cohort, comp):
    h = D["cmp2"][(D["cmp2"].cohort == cohort) & (D["cmp2"].comparison == comp)]
    assert len(h) == 1, (cohort, comp)
    return h.iloc[0]

def DT(unit, label):
    h = D["det"][(D["det"].unit == unit) & (D["det"].label == label)]
    assert len(h) == 1, (unit, label)
    return h.iloc[0]

def E3(lid):
    h = D["ext3"][D["ext3"].ligand_id == lid]
    assert len(h) == 1
    return h.iloc[0]

def cci(r): return f"{r3(r.c_index)} [{r3(r.c_ci_lo)}, {r3(r.c_ci_hi)}]"
def aci(r): return f"{r3(r.auc_mic_le8)} [{r3(r.auc_ci_lo)}, {r3(r.auc_ci_hi)}]"
def auci(r): return f"{r3(r.roc_auc)} [{r3(r.roc_auc_ci_lo)}, {r3(r.roc_auc_ci_hi)}]"
def dci(r): return f"[{f3(r.dc_lo, True)}, {f3(r.dc_hi, True)}]"
def dai(r): return f"[{f3(r.da_lo, True)}, {f3(r.da_hi, True)}]"

# sanity checks against the task brief
_m = D["maps"]
assert len(_m) == 120 and _m.identical_sha256.all() and _m.n_grid_points_differ.sum() == 0 and _m.n_grid_values.eq(166375).all()
assert D["sum1"]["n_score_identical"] == 1134 and D["sum1"]["max_abs_score_diff"] == 0.0
assert abs(M2("n184_all", "CoxGB_D").c_index - 0.7226) < 1e-9
assert abs(M2("n184_all", "pEnz").c_index - 0.8225) < 1e-9
