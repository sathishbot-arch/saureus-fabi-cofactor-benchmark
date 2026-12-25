import sys; sys.path.insert(0, "/workspace/abr-fabi-q1/revision_phase2/scripts")
from style import *
import pandas as pd, numpy as np, json
from scipy.stats import spearmanr, pearsonr

feat = pd.read_csv(f"{PKG}/gate2/gate2_chembl134_abr_features.csv")
assert len(feat) == 134
aud = pd.read_csv(f"{P1}/endpoint_audit.csv").set_index("molecule_chembl_id")
ext = pd.read_csv(f"{PKG}/tables_jcim/Table4_external_clean.csv")

fig, axs = plt.subplots(2, 2, figsize=(7.2, 6.2))
# A enzyme vs pMIC
ax = axs[0, 0]
x = feat.pIC50.values; y = feat.pMIC.values
rho = spearmanr(x, y); r = pearsonr(x, y)
ki = feat.molecule_chembl_id.map(aud.enzyme_types)
mk = {"IC50": ("o", BLUE, "IC$_{50}$ only"), "IC50+Ki": ("s", ORANGE, "IC$_{50}$ + K$_i$"), "Ki": ("^", VERM, "K$_i$ only")}
for k, (m, c, lab) in mk.items():
    sel = (ki == k).values
    ax.scatter(x[sel], y[sel], marker=m, s=16, c=c, edgecolors="white", linewidths=0.3, label=f"{lab} (n = {sel.sum()})", alpha=0.85)
b, a = np.polyfit(x, y, 1)
xs = np.linspace(x.min(), x.max(), 10)
ax.plot(xs, a + b * xs, color=BLACK, lw=0.8, ls="--")
fail = ["CHEMBL3322721", "CHEMBL4204517", "CHEMBL5527839"]
for cid in fail:
    rr = feat[feat.molecule_chembl_id == cid].iloc[0]
    ax.scatter([rr.pIC50], [rr.pMIC], s=70, facecolors="none", edgecolors=VERM, linewidths=1.0)
ax.text(0.03, 0.97, f"Spearman ρ = {rho.statistic:+.3f}\nPearson r² = {r.statistic**2:.3f}", transform=ax.transAxes, va="top", fontsize=7)
ax.set_xlabel("Enzyme potency pEnz (pooled IC$_{50}$/K$_i$)")
ax.set_ylabel("Whole-cell pMIC")
ax.set_title("Enzyme potency vs whole-cell pMIC (n = 134)")
ax.legend(loc="upper left", bbox_to_anchor=(0.0, 0.86), frameon=False)
panel(ax, "A")

# B chemical space
ax = axs[0, 1]
coords = pd.read_csv(f"{BASE}/revision_phase2/fig2_mds_coords.csv")
bm = coords[coords.set == "benchmark"]; ex = coords[coords.set == "external"].set_index("id")
ax.scatter(bm.mds1, bm.mds2, s=12, c=GREY, alpha=0.7, label="Benchmark (n = 134)")
names = dict(zip(ext.ID, ext.Compound))
offs = {"GDL05": (4, -9), "GDL09": (-52, 6), "GDL22": (5, 2), "GDL25": (5, -8), "Chloramphenicol": (4, 3)}
for i in ext.ID:
    ax.scatter(ex.loc[i, "mds1"], ex.loc[i, "mds2"], s=36, marker="*", c=VERM, edgecolors=BLACK, linewidths=0.3, zorder=3)
    ax.annotate(str(names[i]).replace(" (+C)", ""), (ex.loc[i, "mds1"], ex.loc[i, "mds2"]), fontsize=5.8, xytext=offs.get(i, (3, 3)), textcoords="offset points")
ax.scatter([], [], s=36, marker="*", c=VERM, edgecolors=BLACK, linewidths=0.3, label="External (n = 5)")
tmax = ext.Tmax_134
ax.text(0.03, 0.03, f"External ECFP4 Tmax {tmax.min():.3f}–{tmax.max():.3f}", transform=ax.transAxes, va="bottom", fontsize=7)
ax.set_xlabel("MDS dimension 1 (ECFP4 Tanimoto distance)")
ax.set_ylabel("MDS dimension 2")
ax.set_title("ECFP4 chemical space")
ax.legend(loc="center left", bbox_to_anchor=(0.0, 0.30), frameon=False)
panel(ax, "B")

# C delta pActivity distribution
ax = axs[1, 0]
dp = feat.delta_pActivity.values
ax.hist(dp, bins=24, color=SKY, edgecolor="white")
ax.axvline(-1.5, color=VERM, lw=1.0, ls="--")
npos = int((dp >= -1.5).sum())
ax.text(0.03, 0.97, f"ΔpActivity ≥ −1.5: {npos}/134\nmedian {np.median(dp):+.2f}", transform=ax.transAxes, va="top", fontsize=7)
ax.set_xlabel("ΔpActivity = pMIC − pEnz")
ax.set_ylabel("Compounds")
ax.set_title("Enzyme-to-whole-cell gap")
panel(ax, "C")

# D MolLogP vs TPSA
ax = axs[1, 1]
act = feat.is_active.values.astype(bool)
ax.scatter(feat.cLogP[act], feat.TPSA[act], s=16, c=GREEN, label=f"Active, MIC ≤ 8 µg/mL (n = {act.sum()})", alpha=0.85, edgecolors="white", linewidths=0.3)
ax.scatter(feat.cLogP[~act], feat.TPSA[~act], s=16, c=GREY, label=f"MIC > 8 µg/mL (n = {(~act).sum()})", alpha=0.85, edgecolors="white", linewidths=0.3)
for cid in fail:
    rr = feat[feat.molecule_chembl_id == cid].iloc[0]
    ax.scatter([rr.cLogP], [rr.TPSA], s=70, facecolors="none", edgecolors=VERM, linewidths=1.0)
ax.scatter([], [], s=70, facecolors="none", edgecolors=VERM, linewidths=1.0, label="Potent enzyme, weak whole-cell")
ax.set_xlabel("RDKit MolLogP")
ax.set_ylabel("TPSA (Å²)")
ax.set_title("Descriptor space of the benchmark")
ax.legend(loc="upper right", frameon=False)
panel(ax, "D")
fig.tight_layout(w_pad=2.2)
save(fig, "Figure2_benchmark_landscape")
print("fig2", rho.statistic, r.statistic**2, npos, ki.value_counts().to_dict(), tmax.min(), tmax.max())
