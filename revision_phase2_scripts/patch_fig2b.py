
s=open('fig2.py').read()
old_start=s.index('for i in ext.ID:')
old_end=s.index('ax.scatter([], [], s=36, marker="*", c=VERM')
s=s[:old_start]+'''offs = {"GDL05": (4, -9), "GDL09": (-52, 6), "GDL22": (5, 2), "GDL25": (5, -8), "Chloramphenicol": (4, 3)}
for i in ext.ID:
    ax.scatter(ex.loc[i, "mds1"], ex.loc[i, "mds2"], s=36, marker="*", c=VERM, edgecolors=BLACK, linewidths=0.3, zorder=3)
    ax.annotate(str(names[i]).replace(" (+C)", ""), (ex.loc[i, "mds1"], ex.loc[i, "mds2"]), fontsize=5.8, xytext=offs.get(i, (3, 3)), textcoords="offset points")
'''+s[old_end:]
s=s.replace('ax.legend(loc="lower left", bbox_to_anchor=(0.0, 0.10), frameon=False)','ax.legend(loc="center left", bbox_to_anchor=(0.0, 0.30), frameon=False)')
s=s.replace('ax.text(0.03, 0.05, f"External ECFP4 Tmax {tmax.min():.3f}–{tmax.max():.3f}"','ax.text(0.03, 0.03, f"External ECFP4 Tmax {tmax.min():.3f}–{tmax.max():.3f}"')
s=s.replace('fig.tight_layout()','fig.tight_layout(w_pad=2.2)')
open('fig2.py','w').write(s)
