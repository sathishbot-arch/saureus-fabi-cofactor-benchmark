
s=open('fig3.py').read()
s=s.replace('keep = name.str.match(r"^(4D44|4ALK|4CV1|6YUR|4ALI|4CV0)")','keep = name.str.match(r"^vina_(4D44|4ALK|4CV1|6YUR|4ALI|4CV0)")')
s=s.replace('labs = [str(x).split()[0] for x in sub[labcol]]','labs = [str(x).replace("vina_", "") for x in sub[labcol]]')
s=s.replace('ax.legend(frameon=False, loc="upper left", fontsize=6.0)','h, l = ax.get_legend_handles_labels()\nax.legend([h[1], h[2], h[0]], [l[1], l[2], l[0]], frameon=False, loc="upper left", fontsize=6.0)')
open('fig3.py','w').write(s)
