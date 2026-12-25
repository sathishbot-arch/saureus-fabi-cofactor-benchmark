import sys; sys.path.insert(0, "/workspace/abr-fabi-q1/revision_phase2/scripts")
from style import *
import pandas as pd, numpy as np

t = pd.read_csv(f"{PKG}/tables_jcim/Table4_external_clean.csv")
bed = pd.read_csv(f"{P1}/bedroc_prevalence_null.csv")
lodo = pd.read_csv(f"{P1}/lodo_metrics.csv")
names = [c.replace(" (+C)", " (+C)") for c in t.Compound]
short = {"Kaurenoic acid": "Kaurenoic\nacid", "Taxoquinone": "Taxoquinone", "Botogenin": "Botogenin", "Hecogenin acetate": "Hecogenin\nacetate", "Chloramphenicol (+C)": "Chloramphenicol\n(+C)"}
labs = [short.get(c, c) for c in t.Compound]

fig, axs = plt.subplots(2, 2, figsize=(7.3, 6.3))
# A ranks
ax = axs[0, 0]
x = np.arange(len(t)); w = 0.2
ax.bar(x - 1.5*w, t.Apo_rank_Boltz, w, color=ORANGE, label="R− Boltzmann")
ax.bar(x - 0.5*w, t.Holo_rank_Boltz, w, color=BLUE, label="R+ Boltzmann")
ax.bar(x + 0.5*w, t.Apo_rank_Mean, w, color="#F2C879", label="R− mean")
ax.bar(x + 1.5*w, t.Holo_rank_Mean, w, color=SKY, label="R+ mean")
ax.set_xticks(x); ax.set_xticklabels(labs, fontsize=6.0, rotation=30, ha="right")
ax.set_ylabel("Rank among 189 (1 = best score)")
ax.set_ylim(0, 230)
ax.set_title("External compounds: R− vs R+ ranks")
ax.legend(frameon=False, ncol=2, fontsize=5.8, loc="upper left")
panel(ax, "A")

# B per-structure R+ scores
ax = axs[0, 1]
pdbs = ["4D44", "4ALK", "4CV1", "6YUR", "4ALI", "4CV0"]
for i, (_, r) in enumerate(t.iterrows()):
    vals = [r[f"holo_{p}"] for p in pdbs]
    ax.plot(range(6), vals, marker="o", ms=3.5, lw=0.9, label=r.Compound.replace(" (+C)", " (+C)"))
    for j, v in enumerate(vals):
        if v > 0:
            ax.scatter([j], [v], s=55, facecolors="none", edgecolors=VERM, linewidths=1.0, zorder=4)
ax.axhline(0, color=BLACK, lw=0.6, ls="--")
ax.set_xticks(range(6)); ax.set_xticklabels(pdbs)
ax.set_ylabel("R+ Vina score (kcal/mol)")
ax.set_title("Per-structure cofactor-retained scores")
ax.legend(frameon=False, fontsize=5.6, loc="center right", ncol=1)
panel(ax, "B")

# C observed vs predicted
ax = axs[1, 0]
x = np.arange(len(t)); w = 0.26
ax.bar(x - w, t.ATCC_pMIC, w, color=GREY, label="Observed ATCC 29213 pMIC")
ax.bar(x, t.pred_pMIC_ET, w, color=GREEN, label="ExtraTrees prediction")
ax.bar(x + w, t.pred_pMIC_Ridge, w, color=PURPLE, label="Ridge prediction")
ax.set_xticks(x); ax.set_xticklabels(labs, fontsize=6.0, rotation=30, ha="right")
ax.set_ylabel("pMIC")
ax.set_title("Out-of-domain pMIC predictions")
ax.legend(frameon=False, fontsize=5.8, loc="upper left")
ax.set_ylim(0, 7.2)
panel(ax, "C")

# D LODO
ax = axs[1, 1]
order = ["E", "E_C", "E_D", "offset_mean", "offset_C", "offset_D"]
lab = {"E": "pIC$_{50}$ only", "E_C": "Direct C + pIC$_{50}$", "E_D": "Direct D + pIC$_{50}$",
       "offset_mean": "pIC$_{50}$ + mean shift", "offset_C": "pIC$_{50}$ + shift from C", "offset_D": "pIC$_{50}$ + shift from D"}
lm = lodo.set_index("model").loc[order]
yy = np.arange(len(lm))[::-1]
cols = [GREEN, ORANGE, VERM, BLUE, SKY, PURPLE]
ax.barh(yy, lm.rho, color=cols, height=0.62)
ax.set_yticks(yy); ax.set_yticklabels([lab[m] for m in order], fontsize=6.2)
ax.set_xlabel("Leave-one-document-out Spearman ρ (n = 110)")
ax.set_title("Document-held-out prediction of pMIC")
ax.set_xlim(0, 0.9)
for y, v in zip(yy, lm.rho):
    ax.text(v + 0.015, y, f"{v:+.3f}", va="center", fontsize=6.2)
panel(ax, "D", dx=-0.34)
fig.tight_layout(w_pad=2.0, h_pad=1.6)
save(fig, "Figure5_external_extrapolation")
print(lm[["n","rho","R2"]].round(3).to_string())
