import sys; sys.path.insert(0, "/workspace/abr-fabi-q1/revision_phase2/scripts")
from style import *
import pandas as pd, numpy as np

cb = pd.read_csv(f"{P1}/cluster_bootstrap_all_models.csv")
pc = pd.read_csv(f"{P1}/paired_cluster_bootstrap_comparisons.csv")
sc = pd.read_csv(f"{P1}/sensitivity_scenarios_comparisons.csv")
bed = pd.read_csv(f"{P1}/bedroc_prevalence_null.csv")

def forest(ax, items, title, xlabel):
    yy = np.arange(len(items))[::-1]
    for y, (lab, rho, lo, hi, c) in zip(yy, items):
        ax.plot([lo, hi], [y, y], color=c, lw=1.2)
        ax.plot(rho, y, "o", color=c, ms=4)
    ax.axvline(0, color=GREY, lw=0.6, ls=":")
    ax.set_yticks(yy); ax.set_yticklabels([i[0] for i in items], fontsize=6.2)
    ax.set_xlabel(xlabel)
    ax.set_title(title, fontsize=7.6)

def get(target, pred):
    r = cb[(cb.target == target) & (cb.predictor == pred)].iloc[0]
    return r

fig, axs = plt.subplots(2, 2, figsize=(7.5, 6.8))

items = []
spec = [
    ("pMIC", "baseline_pEnz", "pEnz (measured enzyme potency)", GREEN),
    ("pMIC", "baseline_raw_4ALI", "Raw R+ 4ALI Vina score", BLUE),
    ("pMIC", "D_ExtraTrees", "Model D ExtraTrees", VERM),
    ("pMIC", "C_ExtraTrees", "Model C ExtraTrees", ORANGE),
    ("pMIC", "baseline_harmonic_consensus", "Unfitted harmonic-rank consensus", PURPLE),
    ("pMIC", "baseline_raw_4CV0", "Raw R+ 4CV0 Vina score", SKY),
    ("pMIC", "A_RandomForest", "Model A RandomForest", GREY),
]
for t, p, lab, c in spec:
    r = get(t, p)
    items.append((f"{lab}\nρ = {r.rho:+.3f}", r.rho, r.scaffold_ci_lo, r.scaffold_ci_hi, c))
forest(axs[0, 0], items, "pMIC: scaffold-cluster 95% CI", "Spearman ρ")
panel(axs[0, 0], "A", dx=-0.42)

items = []
spec = [
    ("delta_pActivity", "D_Ridge", "Model D Ridge", VERM),
    ("delta_pActivity", "D_ExtraTrees", "Model D ExtraTrees", "#B35A00"),
    ("delta_pActivity", "C_ExtraTrees", "Model C ExtraTrees", ORANGE),
    ("delta_pActivity", "C_Ridge", "Model C Ridge", "#C9A227"),
    ("delta_pActivity", "B_ExtraTrees", "Model B ExtraTrees", BLUE),
    ("delta_pActivity", "A_HistGBR", "Model A HistGBR", GREY),
]
for t, p, lab, c in spec:
    r = get(t, p)
    items.append((f"{lab}\nρ = {r.rho:+.3f}, R² = {r.R2:+.3f}", r.rho, r.scaffold_ci_lo, r.scaffold_ci_hi, c))
forest(axs[0, 1], items, "ΔpActivity: cluster 95% CI", "Spearman ρ")
panel(axs[0, 1], "B", dx=-0.46)

# C paired comparisons
ax = axs[1, 0]
want = [
    ("pMIC D vs C, same estimator (ExtraTrees)", "pMIC: D vs C (ExtraTrees)"),
    ("pMIC D vs C, same estimator (Ridge)", "pMIC: D vs C (Ridge)"),
    ("pMIC D (ExtraTrees) vs raw 4CV0 score", "pMIC: D vs raw R+ 4CV0"),
    ("pMIC D (ExtraTrees) vs raw 4ALI score", "pMIC: D vs raw R+ 4ALI"),
    ("pMIC D (ExtraTrees) vs unfitted harmon", "pMIC: D vs harmonic consensus"),
    ("pMIC pEnz+shift(D) vs pEnz+mean shift", "pMIC: pEnz+Δ(D) vs pEnz+mean shift"),
    ("delta_pActivity D vs C, same estimator (Ridge)", "ΔpActivity: D vs C (Ridge)"),
    ("delta_pActivity D (Ridge) vs C (ExtraT", "ΔpActivity: D Ridge vs best C"),
]
items = []
for key, lab in want:
    hit = pc[pc.comparison.str.startswith(key)]
    if len(hit) == 0:
        print("MISSING", key)
        continue
    r = hit.iloc[0]
    c = VERM if r.target != "pMIC" else BLUE
    items.append((f"{lab}\nΔρ = {r.delta_rho:+.3f}, p = {r.p:.3f}", r.delta_rho, r.ci_lo, r.ci_hi, c))
forest(ax, items, "Paired scaffold-cluster Δρ", "Δ Spearman ρ")
panel(ax, "C", dx=-0.50)

# D sensitivity of delta D vs C Ridge
ax = axs[1, 1]
sens = sc[sc.comparison == "delta_pActivity D vs C (Ridge)"].copy()
order = ["S0_original_archived_oof", "S2_pMIC_median_of_logs", "S3_IC50_only_enzyme_endpoint", "S4_IC50_only_and_pMIC_median_of_logs", "S5_unflagged_MIC_records_median_of_logs", "S6_exclude_MW_gt_700", "S7_unflagged_IC50only_exclude_MW_gt_700"]
labels = {
 "S0_original_archived_oof": "Original endpoints (n = 134)",
 "S2_pMIC_median_of_logs": "pMIC = median of logs (n = 134)",
 "S3_IC50_only_enzyme_endpoint": "IC$_{50}$-only enzyme endpoint (n = 131)",
 "S4_IC50_only_and_pMIC_median_of_logs": "IC$_{50}$-only + median of logs (n = 131)",
 "S5_unflagged_MIC_records_median_of_logs": "Unflagged MIC + IC$_{50}$-only (n = 131)",
 "S6_exclude_MW_gt_700": "Exclude MW > 700 Da (n = 130)",
 "S7_unflagged_IC50only_exclude_MW_gt_700": "Unflagged + IC$_{50}$-only + MW ≤ 700 (n = 127)",
}
sens = sens.set_index("scenario").loc[order]
yy = np.arange(len(sens))[::-1]
for y, (scen, r) in zip(yy, sens.iterrows()):
    c = VERM if r.delta_rho < 0 else BLUE
    ax.plot([r.ci_lo, r.ci_hi], [y, y], color=c, lw=1.2)
    ax.plot(r.delta_rho, y, "o", color=c, ms=4)
ax.axvline(0, color=GREY, lw=0.6, ls=":")
ax.set_yticks(yy)
ax.set_yticklabels([f"{labels[s]}\nΔρ = {r.delta_rho:+.3f}, p = {r.p:.3f}" for s, r in sens.iterrows()], fontsize=5.8)
ax.set_xlabel("Δρ, ΔpActivity: D vs C (Ridge)")
ax.set_title("ΔpActivity sensitivity")
panel(ax, "D", dx=-0.62)
fig.tight_layout(w_pad=3.0, h_pad=1.6)
fig.subplots_adjust(left=0.30, right=0.98)
save(fig, "Figure4_scaffold_split_benchmark")
print("fig4 ok")
print(bed.columns.tolist())
