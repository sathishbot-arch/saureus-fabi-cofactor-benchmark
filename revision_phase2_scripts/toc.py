import sys; sys.path.insert(0, "/workspace/abr-fabi-q1/revision_phase2/scripts")
from style import *
from matplotlib.patches import FancyBboxPatch
import pandas as pd

cb = pd.read_csv(f"{P1}/cluster_bootstrap_all_models.csv")
pc = pd.read_csv(f"{P1}/paired_cluster_bootstrap_comparisons.csv")
def row(t, p): return cb[(cb.target == t) & (cb.predictor == p)].iloc[0]
dET = row("pMIC", "D_ExtraTrees"); harm = row("pMIC", "baseline_harmonic_consensus"); dR = row("delta_pActivity", "D_Ridge")
dc = pc[pc.comparison.str.startswith("pMIC D vs C, same estimator (ExtraTrees)")].iloc[0]

fig = plt.figure(figsize=(3.25, 1.75), facecolor="white")
ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, 3.25); ax.set_ylim(0, 1.75); ax.axis("off")
def box(x, y, w, h, fc, ec):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0,rounding_size=0.04", fc=fc, ec=ec, lw=0.7))
def txt(x, y, s, fs=6, c=BLACK, w="normal", ha="center"):
    ax.text(x, y, s, fontsize=fs, color=c, fontweight=w, ha=ha, va="center", linespacing=1.15)
txt(1.625, 1.64, "S. aureus FabI: cofactor retention and scaffold-split benchmarking", 5.6, "#1F3A5F", "bold")
box(0.06, 0.18, 1.50, 1.30, "#F7FBFD", BLUE)
txt(0.81, 1.36, "Native-pose recovery", 6.2, BLUE, "bold")
txt(0.81, 1.12, "Cofactor-retained (R+)", 5.8, BLACK, "bold")
txt(0.81, 0.96, "6/6 redocking at rank 1", 5.8)
txt(0.81, 0.80, "1.2% cofactor overlap", 5.6)
txt(0.81, 0.60, "Cofactor-removed (R−)", 5.8, BLACK, "bold")
txt(0.81, 0.44, "0/6 redocking at rank 1", 5.8)
txt(0.81, 0.28, "98.3% cofactor overlap", 5.6)
box(1.68, 0.84, 1.51, 0.64, "#FFF8EC", "#B26A00")
txt(2.435, 1.38, "pMIC: no reliable gain", 5.8, "#8A4B08", "bold")
txt(2.435, 1.20, f"D vs C Δρ = {dc.delta_rho:+.3f}, p = {dc.p:.2f}", 5.5)
txt(2.435, 1.04, f"Consensus ρ = {harm.rho:+.3f}; D ρ = {dET.rho:+.3f}", 5.5)
box(1.68, 0.18, 1.51, 0.58, "#F4F0FA", PURPLE)
txt(2.435, 0.66, "ΔpActivity: suggestive", 5.8, "#7A3E6D", "bold")
txt(2.435, 0.48, f"D Ridge ρ = {dR.rho:+.3f}, R² = {dR.R2:+.3f}", 5.5)
txt(2.435, 0.32, f"AUC {dR.AUC:.3f}; estimator-dependent", 5.5)
txt(1.625, 0.08, "Access–retention descriptors are a hypothesis, not measured uptake", 4.8, GREY)
save(fig, "ABR_FabI_JCIM_TOC_Graphic")
print("toc ok")
