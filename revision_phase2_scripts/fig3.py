import sys; sys.path.insert(0, "/workspace/abr-fabi-q1/revision_phase2/scripts")
from style import *
import pandas as pd, numpy as np

rd = pd.read_csv(f"{P1}/redocking_rank_breakdown.csv")
poses = pd.read_csv(f"{BASE}/reviewer_feedback_audit/zip1/Analysis/results/pose_check.csv")
t2 = pd.read_csv(f"{PKG}/tables_jcim/Table2_gate1_clean.csv")
order = ["4D44", "4ALK", "4CV1", "6YUR", "4ALI", "4CV0"]

fig, axs = plt.subplots(2, 2, figsize=(7.2, 6.0))
# A redocking RMSD
ax = axs[0, 0]
xpos = np.arange(len(order)); w = 0.36
rm = rd[rd.state == "Rminus"].set_index("pdb").loc[order]
rp = rd[rd.state == "Rplus"].set_index("pdb").loc[order]
ax.bar(xpos - w/2, rm.top1_rmsd, w, color=ORANGE, label="R− top-1 RMSD")
ax.bar(xpos + w/2, rp.top1_rmsd, w, color=BLUE, label="R+ top-1 RMSD")
ax.scatter(xpos - w/2, rm.best_rmsd, marker="v", s=18, c=VERM, zorder=3, label="R− best of returned poses")
ax.axhline(2.0, color=BLACK, ls="--", lw=0.8)
ax.text(5.45, 2.12, "2.0 Å", fontsize=6.2, ha="right")
ax.set_xticks(xpos); ax.set_xticklabels(order)
ax.set_ylabel("Heavy-atom RMSD (Å)")
ax.set_title("Native-ligand redocking")
h, l = ax.get_legend_handles_labels()
ax.legend([h[1], h[2], h[0]], [l[1], l[2], l[0]], frameon=False, loc="upper left", fontsize=6.0)
ax.set_ylim(0, 8.2)
panel(ax, "A")

# B distance distributions
ax = axs[0, 1]
for state, lab, c in [("truly_apo", "Cofactor-removed (R−)", ORANGE), ("single_cofactor_true_holo", "Cofactor-retained (R+)", BLUE)]:
    v = np.sort(poses[poses.state == state].distance_A.values)
    ax.plot(v, np.arange(1, len(v)+1)/len(v), color=c, lw=1.3, label=lab)
ax.axvline(2.0, color=BLACK, ls="--", lw=0.8)
ax.set_xlabel("Minimum distance to reference cofactor atoms (Å)")
ax.set_ylabel("Cumulative fraction of poses")
ax.set_title("Overlap with reference cofactor coordinates")
ax.set_xlim(0, 8)
pa = 100*poses[poses.state=="truly_apo"].overlap.mean()
pb = 100*poses[poses.state=="single_cofactor_true_holo"].overlap.mean()
ax.text(0.40, 0.55, f"< 2 Å:\nR− {pa:.1f}%\nR+ {pb:.1f}%", transform=ax.transAxes, fontsize=7)
ax.legend(frameon=False, loc="lower right")
panel(ax, "B")

# C per-PDB pMIC correlations of raw scores
ax = axs[1, 0]
print(t2.columns.tolist())
print(t2.iloc[:,0].tolist())
labcol = t2.columns[0]
rows = []
for _, r in t2.iterrows():
    rows.append(r)
# plot if columns exist
cols = t2.columns.tolist()
# expected Method, apo rho pmic, holo rho pmic
name = t2[labcol].astype(str)
keep = name.str.match(r"^vina_(4D44|4ALK|4CV1|6YUR|4ALI|4CV0)")
sub = t2[keep].copy()
# find rho pMIC columns
cand = [c for c in cols if "pMIC" in c]
print("pmic cols", cand)
apo_c = [c for c in cand if c.lower().startswith("apo")][0]
hol_c = [c for c in cand if "holo" in c.lower()][0]
labs = [str(x).replace("vina_", "") for x in sub[labcol]]
yy = np.arange(len(sub))
ax.barh(yy + 0.18, sub[apo_c].astype(float), 0.34, color=ORANGE, label="R− raw Vina score")
ax.barh(yy - 0.18, sub[hol_c].astype(float), 0.34, color=BLUE, label="R+ raw Vina score")
ax.axvline(0, color=BLACK, lw=0.6)
ax.set_yticks(yy); ax.set_yticklabels(labs)
ax.invert_yaxis()
ax.set_xlabel("Spearman ρ with whole-cell pMIC (n = 134)")
ax.set_title("Raw docking scores vs pMIC")
ax.legend(frameon=False, loc="lower right", fontsize=6.0)
panel(ax, "C", dx=-0.22)

# D R+ overlap compounds
ax = axs[1, 1]
ov = poses[(poses.state == "single_cofactor_true_holo") & (poses.overlap)]
cnt = ov.groupby("id").size().sort_values(ascending=False)
mw = pd.read_csv(f"{P1}/endpoint_audit.csv").set_index("molecule_chembl_id").mw
labels = [f"{i}\n{mw.get(i, np.nan):.0f} Da" if i in mw.index else i for i in cnt.index]
ax.bar(np.arange(len(cnt)), cnt.values, color=BLUE, width=0.6)
ax.set_xticks(np.arange(len(cnt))); ax.set_xticklabels(labels, fontsize=5.8)
ax.set_ylabel("R+ poses with overlap (< 2 Å)")
ax.set_title(f"All {int(cnt.sum())} R+ overlaps come from {len(cnt)} compounds")
ax.set_ylim(0, max(cnt.values)+1.5)
for i, v in enumerate(cnt.values):
    ax.text(i, v + 0.1, str(int(v)), ha="center", fontsize=7)
panel(ax, "D")
fig.tight_layout(w_pad=2.0)
save(fig, "Figure3_cofactor_retention")
print("fig3", pa, pb, cnt.to_dict())
