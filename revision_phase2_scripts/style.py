import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 7.5, "axes.titlesize": 8.2, "axes.titleweight": "bold",
    "axes.labelsize": 7.5, "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 6.6,
    "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
    "axes.spines.top": False, "axes.spines.right": False,
    "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
})
BLUE="#0072B2"; ORANGE="#E69F00"; VERM="#D55E00"; GREEN="#009E73"; PURPLE="#CC79A7"; SKY="#56B4E9"; BLACK="#1A1A1A"; GREY="#8C8C8C"
BASE="/workspace/abr-fabi-q1"
P1=BASE+"/revision_phase1/results"
PKG=BASE+"/revision_phase1/pkg/ABR_FabI_JCIM_Data_Package"
OUT=BASE+"/revision_phase2/figures"
def save(fig, name):
    fig.savefig(f"{OUT}/{name}.png", dpi=600, facecolor="white")
    fig.savefig(f"{OUT}/{name}.pdf", facecolor="white")
    plt.close(fig)
def panel(ax, L, dx=-0.16, dy=1.08):
    ax.text(dx, dy, L, transform=ax.transAxes, fontsize=10, fontweight="bold", va="top", ha="left")
