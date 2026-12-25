import sys
sys.path.insert(0, "/workspace/abr-fabi-q1/revision_phase2/scripts")
from style import *
import pandas as pd, numpy as np
from sklearn.metrics import roc_curve, roc_auc_score
import matplotlib.gridspec as gridspec
from matplotlib.lines import Line2D

NX = BASE + "/novelty_extensions"
FIGJ = BASE + "/jcim_submission/figures_jcim"

# ---------- data ----------
pw = pd.read_csv(f"{NX}/redox_swap/paired_wilcoxon_native_vs_redoxswap.csv")
ctx = pw[pw.comparison.str.startswith("Context")].iloc[0]
pool = pw[pw.comparison.str.startswith("Pooled same-backbone")].iloc[0]
maps = pd.read_csv(f"{NX}/redox_swap/vina_map_comparison_native_vs_redoxswap.csv")
assert maps.identical_sha256.all() and maps.n_grid_points_differ.sum() == 0
prs = pd.read_csv(f"{NX}/redox_swap/paired_native_vs_redoxswap_1134.csv")
assert prs.delta_swap_minus_native.abs().max() == 0.0 and len(prs) == 1134
w = prs.pivot(index="ligand_id", columns="pdb_id", values="vina_aff_native")
ndp = w[["4CV1", "4CV0"]].mean(axis=1).values
nap = w[["4D44", "4ALK", "6YUR", "4ALI"]].mean(axis=1).values
assert abs(ndp.mean() - ctx.mean_swap) < 1e-3 and abs(nap.mean() - ctx.mean_native) < 1e-3

met = pd.read_csv(f"{NX}/censored_regression/censored_cv_metrics_verified.csv")
m184 = met[met.cohort == "n184_all"].set_index("predictor")

det = pd.read_csv(f"{NX}/cofactor_detector/delta_score_cof_detection_performance.csv")
pp = pd.read_csv(f"{NX}/cofactor_detector/delta_score_cof_pose_pairs_1134.csv")
cl = pd.read_csv(f"{NX}/cofactor_detector/delta_score_cof_compound_level_189.csv")
ext = pd.read_csv(f"{NX}/cofactor_detector/external5_delta_score_cof_compound.csv")
d_ov = det[(det.unit == "pose_pair_1134") & (det.label == "overlap_lt2A_Rminus")].iloc[0]
d_ri = det[(det.unit == "pose_pair_1134") & (det.label == "rank_inflation")].iloc[0]
d_bz = det[(det.unit == "compound_189_boltzmann") & (det.label == "rank_inflation_boltzmann")].iloc[0]

fig = plt.figure(figsize=(7.5, 8.9))
gs = gridspec.GridSpec(2, 2, figure=fig, height_ratios=[1.0, 1.12], hspace=0.40, wspace=0.62,
                       left=0.075, right=0.975, top=0.945, bottom=0.06)

# ================= Panel A =================
gsA = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=gs[0, 0], width_ratios=[1.0, 1.25], wspace=0.55)
axA1 = fig.add_subplot(gsA[0]); axA2 = fig.add_subplot(gsA[1])
dv = prs.delta_swap_minus_native.values
axA1.hist(dv, bins=np.linspace(-0.5, 0.5, 21), color=BLUE, edgecolor="white", lw=0.4)
axA1.set_xlim(-0.5, 0.5)
axA1.set_xlabel("ΔScore, swapped − native\n(kcal/mol)", fontsize=6.8)
axA1.set_ylabel("Pose pairs", fontsize=7)
axA1.set_title("Same backbone,\nopposite cofactor", fontsize=7.4)
axA1.text(0.5, 0.95, f"1,134/1,134 pairs\nΔScore = 0.000\n{len(maps)} affinity maps:\n0 differing grid points",
          transform=axA1.transAxes, ha="center", va="top", fontsize=6.0,
          bbox=dict(boxstyle="round,pad=0.3", fc="#F2F2F2", ec="#BBBBBB", lw=0.5))
axA1.set_ylim(0, 1134 * 1.75)

LO, HI = -13.0, 1.0
def clip(v): return np.clip(v, LO + 0.15, HI - 0.15)
rng = np.random.default_rng(42)
for i, (vals, col, lab) in enumerate([(ndp, VERM, "Native NDP\n(4CV1, 4CV0)"), (nap, GREEN, "Native NAP\n(4D44, 4ALK,\n6YUR, 4ALI)")]):
    bp = axA2.boxplot([clip(vals)], positions=[i], widths=0.5, patch_artist=True, showfliers=False,
                      medianprops=dict(color="black", lw=0.9), boxprops=dict(lw=0.6), whiskerprops=dict(lw=0.6), capprops=dict(lw=0.6))
    bp["boxes"][0].set_facecolor(col); bp["boxes"][0].set_alpha(0.35)
    jit = rng.uniform(-0.17, 0.17, len(vals))
    axA2.scatter(i + jit, clip(vals), s=4, color=col, alpha=0.65, lw=0, zorder=3)
    n_hi = int((vals > HI).sum())
    if n_hi:
        axA2.scatter(i + rng.uniform(-0.12, 0.12, n_hi), np.full(n_hi, HI - 0.15), marker="^", s=12, color=col, zorder=4)
    axA2.plot([i - 0.28, i + 0.28], [vals.mean(), vals.mean()], color="black", lw=1.0, ls=(0, (2, 1.5)), zorder=5)
axA2.set_ylim(LO, HI + 8.0)
axA2.set_xlim(-0.55, 1.55)
axA2.set_xticks([0, 1]); axA2.set_xticklabels(["NDP\n4CV1, 4CV0", "NAP\n4D44, 4ALK,\n6YUR, 4ALI"], fontsize=6.0)
axA2.set_ylabel("Per-ligand mean Vina score (kcal/mol)", fontsize=6.8)
axA2.set_title("Native structures,\nconfounded comparison", fontsize=7.4)
n_ndp_hi = int((ndp > HI).sum()); n_nap_hi = int((nap > HI).sum())
axA2.text(0.5, 0.985, f"mean {ndp.mean():.2f} vs {nap.mean():.2f}\nmedian diff {ctx.median_diff:.3f}\nWilcoxon p = 5.86 × 10$^{{-27}}$",
          transform=axA2.transAxes, ha="center", va="top", fontsize=6.0,
          bbox=dict(boxstyle="round,pad=0.3", fc="#F2F2F2", ec="#BBBBBB", lw=0.5))
axA2.set_xlabel(f"▲ scores > +{HI:.0f} drawn at +{HI:.0f} (NDP n = {n_ndp_hi}, NAP n = {n_nap_hi}); dashed = mean", fontsize=5.2, color="#444444", labelpad=3)
fig.text(0.012, 0.985, "A", fontsize=11, fontweight="bold", va="top", ha="left")

# ================= Panel B =================
gsB = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=gs[0, 1], wspace=0.12)
axB1 = fig.add_subplot(gsB[0]); axB2 = fig.add_subplot(gsB[1])
spec = [
    ("raw_Rplus_4CV0", "Raw R+ 4CV0\nVina score", SKY),
    ("harmonic_rank_consensus", "Unfitted harmonic-\nrank consensus", PURPLE),
    ("Tobit_D", "Linear Tobit D", ORANGE),
    ("CoxPH_D", "Linear CoxPH D", ORANGE),
    ("CoxGB_C", "CoxGB C\n(descriptors)", BLUE),
    ("CoxGB_D", "CoxGB D (docking\n+ descriptors)", VERM),
    ("pEnz", "pEnz\n(ceiling)", GREEN),
]
yy = np.arange(len(spec))[::-1]
for ax, (k, lo, hi, chance, xl) in zip([axB1, axB2], [("c_index", "c_ci_lo", "c_ci_hi", 0.5, "Censoring-aware C-index"),
                                                     ("auc_mic_le8", "auc_ci_lo", "auc_ci_hi", 0.5, "ROC-AUC (MIC ≤ 8 µg/mL)")]):
    for y, (p, lab, c) in zip(yy, spec):
        r = m184.loc[p]
        ax.plot([r[lo], r[hi]], [y, y], color=c, lw=1.3)
        ax.plot(r[k], y, "o", color=c, ms=4.5, mec="black" if p == "CoxGB_D" else c, mew=0.6)
        ax.text(r[k], y + 0.28, f"{r[k]:.3f}", ha="center", va="bottom", fontsize=5.6, color="#222222")
    ax.axvline(chance, color=GREY, lw=0.6, ls=":")
    ax.set_ylim(-0.6, len(spec) - 0.3)
    ax.set_xlim(0.40, 1.0)
    ax.set_xlabel(xl, fontsize=7)
    ax.set_yticks(yy)
axB1.set_yticklabels([s[1] for s in spec], fontsize=6.0)
axB2.set_yticklabels([])
axB1.set_title("C-index", fontsize=7.6); axB2.set_title("ROC-AUC", fontsize=7.6)
fig.text(0.745, 0.993, "n = 184, 68 scaffolds, 5,000 scaffold-cluster bootstraps", ha="center", va="top", fontsize=6.4)
fig.text(0.505, 0.985, "B", fontsize=11, fontweight="bold", va="top", ha="left")

# ================= Panel C =================
gsC = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=gs[1, :], width_ratios=[1.0, 1.15], wspace=0.32)
axC1 = fig.add_subplot(gsC[0]); axC2 = fig.add_subplot(gsC[1])
curves = [
    (pp.overlap_lt2A_Rminus.astype(int).values, pp.delta_score_cof.values, d_ov, BLUE,
     f"Overlap < 2.0 Å, 1,134 pose pairs\nAUC = {d_ov.roc_auc:.3f} [{d_ov.roc_auc_ci_lo:.3f}, {d_ov.roc_auc_ci_hi:.3f}]"),
    (pp.rank_inflation.astype(int).values, pp.delta_score_cof.values, d_ri, ORANGE,
     f"Rank inflation, 1,134 pose pairs\nAUC = {d_ri.roc_auc:.3f} [{d_ri.roc_auc_ci_lo:.3f}, {d_ri.roc_auc_ci_hi:.3f}]"),
    (cl.rank_inflation_boltzmann.astype(int).values, cl.delta_score_cof_boltzmann.values, d_bz, VERM,
     f"Rank inflation, Boltzmann, 189 compounds\nAUC = {d_bz.roc_auc:.3f} [{d_bz.roc_auc_ci_lo:.3f}, {d_bz.roc_auc_ci_hi:.3f}]"),
]
for y, s, r, c, lab in curves:
    auc = roc_auc_score(y, s)
    assert abs(round(auc, 4) - r.roc_auc) < 1e-4, (auc, r.roc_auc)
    fpr, tpr, _ = roc_curve(y, s)
    axC1.plot(fpr, tpr, color=c, lw=1.4, label=lab)
axC1.plot([0, 1], [0, 1], color=GREY, lw=0.7, ls=":")
axC1.set_xlim(-0.02, 1.02); axC1.set_ylim(-0.02, 1.02)
axC1.set_xlabel("False-positive rate"); axC1.set_ylabel("True-positive rate")
axC1.set_title("ΔScore$_{cof}$ = Score(R+) − Score(R−) as detector", fontsize=7.6)
axC1.legend(loc="lower right", frameon=False, fontsize=5.8, handlelength=1.6)
axC1.text(0.03, 0.97, f"Overlap label, ΔScore$_{{cof}}$ ≥ +1.0, +1.5, +2.0:\nspecificity {d_ov['spec_at_1.0']*100:.0f}%, PPV {d_ov['ppv_at_1.0']*100:.0f}%",
          transform=axC1.transAxes, ha="left", va="top", fontsize=5.8,
          bbox=dict(boxstyle="round,pad=0.3", fc="#F2F2F2", ec="#BBBBBB", lw=0.5))
fig.text(0.012, 0.505, "C", fontsize=11, fontweight="bold", va="top", ha="left")

# slope chart of external compounds, with a numeric table underneath
gsC2 = gridspec.GridSpecFromSubplotSpec(2, 1, subplot_spec=gsC[1], height_ratios=[1.0, 0.70], hspace=0.50)
axC2 = fig.add_subplot(gsC2[0]); axT = fig.add_subplot(gsC2[1]); axT.axis("off")
order = ["GDL22", "GDL25", "GDL05", "GDL09", "Chloramphenicol"]
ext = ext.set_index("ligand_id").loc[order]
cols = {"GDL22": VERM, "GDL25": VERM, "GDL05": GREY, "GDL09": GREY, "Chloramphenicol": BLUE}
mk = {"GDL22": "o", "GDL25": "s", "GDL05": "^", "GDL09": "v", "Chloramphenicol": "D"}
for lid, r in ext.iterrows():
    axC2.plot([0, 1], [r.rank_boltzmann_Rminus, r.rank_boltzmann_Rplus], color=cols[lid], lw=1.4,
              marker=mk[lid], ms=4.5, label=names_[lid] if (names_ := None) else None)
axC2.set_xlim(-0.15, 1.15)
axC2.set_ylim(196, -4)
axC2.set_xticks([0, 1]); axC2.set_xticklabels(["R− rank\n(Boltzmann)", "R+ rank\n(Boltzmann)"], fontsize=6.6)
axC2.set_ylabel("Rank among 189 compounds (1 = best)", fontsize=7)
axC2.set_title("External ACS Omega 2026 compounds", fontsize=7.6)
loff = {"GDL22": -7, "GDL25": 8, "GDL05": 0, "GDL09": 0, "Chloramphenicol": 0}
roff = {"GDL22": 0, "GDL25": -5, "GDL05": 0, "GDL09": 0, "Chloramphenicol": 6}


names = {"GDL22": "Botogenin (GDL22)", "GDL25": "Hecogenin acetate (GDL25)", "GDL05": "Kaurenoic acid (GDL05)",
         "GDL09": "Taxoquinone (GDL09)", "Chloramphenicol": "Chloramphenicol (+C)"}
def fm(x): return (f"{x:+.2f}").replace("-", "−")
cells = []
for lid, r in ext.iterrows():
    flag = "yes" if bool(r.rank_inflation_boltzmann) else "no"
    cells.append([names[lid], f"#{int(r.rank_boltzmann_Rminus)} → #{int(r.rank_boltzmann_Rplus)}",
                  fm(r.delta_score_cof_boltzmann), fm(r.delta_score_cof_mean), flag])
tbl = axT.table(cellText=cells, colLabels=["Compound", "Rank R− → R+", "Δ$_{cof}$ Boltz.", "Δ$_{cof}$ mean", "Flag"],
               loc="upper center", cellLoc="center", colLoc="center", bbox=[0.0, 0.10, 1.0, 0.90],
               colWidths=[0.35, 0.19, 0.17, 0.18, 0.11])
tbl.auto_set_font_size(False); tbl.set_fontsize(5.3)
for (ri, ci), cell in tbl.get_celld().items():
    cell.set_linewidth(0.3); cell.set_edgecolor("#999999")
    if ri == 0:
        cell.set_facecolor("#E8EEF5"); cell.get_text().set_fontweight("bold"); cell.set_height(cell.get_height()*1.3)
    else:
        lid = order[ri - 1]
        if ci == 0:
            cell.get_text().set_color(cols[lid]); cell.get_text().set_fontweight("bold")
        cell.set_facecolor("white")
axT.text(0.0, 0.0, "Rank-inflation flag: top 20% in R− and bottom 50% in R+ (Boltzmann rank).", transform=axT.transAxes,
         ha="left", va="bottom", fontsize=5.3, color="#444444")

for ext_ in ["png", "pdf"]:
    fig.savefig(f"{FIGJ}/Figure6_Novelty_Extensions.{ext_}", dpi=600, facecolor="white")
print("saved", "ndp>1:", n_ndp_hi, "nap>1:", n_nap_hi)
