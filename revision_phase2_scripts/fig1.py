import sys; sys.path.insert(0, "/workspace/abr-fabi-q1/revision_phase2/scripts")
from style import *
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
import pandas as pd

cb = pd.read_csv(f"{P1}/cluster_bootstrap_all_models.csv")
pc = pd.read_csv(f"{P1}/paired_cluster_bootstrap_comparisons.csv")
def row(t, p): return cb[(cb.target == t) & (cb.predictor == p)].iloc[0]
def comp(name): return pc[pc.comparison.str.startswith(name)].iloc[0]
dET = row("pMIC", "D_ExtraTrees"); harm = row("pMIC", "baseline_harmonic_consensus")
dR = row("delta_pActivity", "D_Ridge")
dc_pmic = comp("pMIC D vs C, same estimator (ExtraTrees)")
dc_dp = comp("delta_pActivity D vs C, same estimator (Ridge)")
poses = pd.read_csv(f"{BASE}/reviewer_feedback_audit/zip1/Analysis/results/pose_check.csv")
ov = {s: 100 * g.overlap.mean() for s, g in poses.groupby("state")}
rd = pd.read_csv(f"{P1}/redocking_rank_breakdown.csv")
pas = rd.groupby("state").top1_pass.sum()

W, H = 7.0, 4.7
fig = plt.figure(figsize=(W, H), facecolor="white")
ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, W); ax.set_ylim(0, H); ax.axis("off")
def box(x, y, w, h, fc, ec, lw=0.9):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.0,rounding_size=0.06", fc=fc, ec=ec, lw=lw, mutation_aspect=1))
def txt(x, y, s, fs=7, c=BLACK, w="normal", ha="left", va="top", ls=1.25):
    ax.text(x, y, s, fontsize=fs, color=c, fontweight=w, ha=ha, va=va, linespacing=ls)
def arrow(x1, y1, x2, y2, c="#444444"):
    ax.add_patch(FancyArrowPatch((x1, y1), (x2, y2), arrowstyle="-|>,head_length=4,head_width=2.6", color=c, lw=0.9, mutation_scale=1))
NAVY = "#1F3A5F"
ax.add_patch(FancyBboxPatch((0.12, 4.27), 6.76, 0.34, boxstyle="round,pad=0,rounding_size=0.05", fc=NAVY, ec=NAVY))
txt(3.5, 4.44, "Cofactor retention in S. aureus FabI docking and scaffold-split whole-cell benchmarking", 8.0, "white", "bold", "center", "center")

cols = [(0.12, 1.58), (1.86, 1.66), (3.68, 1.66), (5.50, 1.38)]
heads = [("1  Curated data", BLUE), ("2  Receptor-state\ndocking comparison", GREEN),
         ("3  Scaffold-split\nbenchmark", VERM), ("4  External\nextrapolation", PURPLE)]
top, bot = 4.15, 1.12
for (x, w), (t, c) in zip(cols, heads):
    box(x, bot, w, top - bot, "#FAFAFA", c, 1.0)
    ax.add_patch(FancyBboxPatch((x, top - 0.40), w, 0.40, boxstyle="round,pad=0,rounding_size=0.05", fc=c, ec=c))
    txt(x + w / 2, top - 0.20, t, 7.2, "white", "bold", "center", "center", 1.1)

x = cols[0][0]
txt(x + 0.07, 3.66, "ChEMBL CHEMBL3994\nS. aureus FabI\n• 184 paired enzyme–MIC\n  inhibitors\n• n = 134 exact MIC\n  (94 actives, MIC ≤ 8 µg/mL)\n• 53 Bemis-Murcko scaffolds\n\nRCSB PDB: 6 FabI structures\n• 4D44, 4ALK, 6YUR, 4ALI\n  (NADP⁺)\n• 4CV1, 4CV0 (NADPH)\n\nACS Omega 2026 [1]\n• 4 natural products +\n  chloramphenicol (+C)", 6.5)

x = cols[1][0]
txt(x + 0.07, 3.66, "Two audited receptor states", 6.8, BLACK, "bold")
box(x + 0.07, 3.02, 1.52, 0.52, "#FFF6E0", ORANGE)
txt(x + 0.13, 3.50, "Cofactor-removed (R−)\n0 cofactor atoms, 0 UNL", 6.3)
box(x + 0.07, 2.42, 1.52, 0.52, "#E6F1F8", BLUE)
txt(x + 0.13, 2.90, "Cofactor-retained (R+)\n55 cofactor atoms (48 + 7 H)", 6.3)
txt(x + 0.07, 2.32, "AutoDock Vina 1.2.7, seed 42\n189 ligands × 6 PDBs × 2 states\n= 2,268 top-ranked poses\n\nNative-ligand redocking (6 PDBs)\nPose QC: Tyr157-OH and\nreference-cofactor distances;\noverlap with reference cofactor\ncoordinates (< 2 Å)", 6.4)

x = cols[2][0]
txt(x + 0.07, 3.66, "Nested feature sets (R+)", 6.8, BLACK, "bold")
items = [("A  Single-PDB 4CV0 score (1)", "#DDDDDD"), ("B  R+ ensemble + geometry (13)", "#BBD7EA"),
         ("C  Access–Retention descriptors (23)", "#F6D9B8"), ("D  Structure + descriptors (36)", "#F2B8A0")]
yy = 3.50
for s, c in items:
    box(x + 0.07, yy - 0.22, 1.52, 0.22, c, "#777777", 0.5)
    txt(x + 0.11, yy - 0.11, s, 6.0, BLACK, "normal", "left", "center")
    yy -= 0.27
txt(x + 0.07, 2.36, "5-fold Bemis-Murcko GroupKFold\n(27, 27, 27, 27, 26)\nEstimators: Ridge, ElasticNet,\nRF, ExtraTrees, HistGBR\nTargets: pMIC and\nΔpActivity = pMIC − pEnz\nScaffold-cluster bootstrap\n(5,000 resamples of 53 scaffolds)\nLeave-one-document-out CV", 6.4)

x = cols[3][0]
txt(x + 0.07, 3.66, "Per compound", 6.8, BLACK, "bold")
txt(x + 0.07, 3.50, "• ECFP4 nearest-neighbor\n  Tanimoto similarity (Tmax)\n• R− vs R+ ranks among\n  189 compounds\n• Positive R+ Vina scores\n  (steric clash indicator)\n• Out-of-domain pMIC\n  predictions\n• Rank sensitivity to\n  score aggregation", 6.4)

for i in range(3):
    x1 = cols[i][0] + cols[i][1]; x2 = cols[i + 1][0]
    arrow(x1 + 0.01, 2.6, x2 - 0.01, 2.6)

box(0.12, 0.05, 6.76, 0.98, "#F3F6F9", NAVY, 0.9)
txt(0.22, 0.97, "Key outcomes (audited single-cofactor receptors)", 7.0, NAVY, "bold")
txt(0.22, 0.80,
    f"Structure — Cofactor-retained (R+): {int(pas['Rplus'])}/6 native redocking pass at rank 1; overlap with reference cofactor coordinates {ov['single_cofactor_true_holo']:.1f}% of 1,134 poses.\n"
    f"                 Cofactor-removed (R−): {int(pas['Rminus'])}/6 pass at rank 1; overlap {ov['truly_apo']:.1f}% (native pose recovered at rank 2 in 4D44 and 4ALK).\n"
    f"pMIC — Model D ExtraTrees ρ = {dET.rho:+.3f}; D vs C (ExtraTrees) Δρ = {dc_pmic.delta_rho:+.3f}, p = {dc_pmic.p:.2f}; unfitted harmonic-rank consensus ρ = {harm.rho:+.3f}.\n"
    f"ΔpActivity — Model D Ridge ρ = {dR.rho:+.3f}, R² = {dR.R2:+.3f}, AUC = {dR.AUC:.3f}; D vs C (Ridge) Δρ = {dc_dp.delta_rho:+.3f}, p = {dc_dp.p:.3f}; estimator- and endpoint-dependent.",
    6.4, BLACK, "normal", "left", "top", 1.45)
save(fig, "Figure1_workflow")
print("fig1 ok", dict(pas), ov)
