
s=open('fig2.py').read()
s=s.replace('ax.legend(loc="lower right", frameon=False)\npanel(ax, "A")','ax.legend(loc="upper left", bbox_to_anchor=(0.0, 0.86), frameon=False)\npanel(ax, "A")')
s=s.replace('ax.set_title("Chemical space of benchmark and external compounds")','ax.set_title("ECFP4 chemical space")')
s=s.replace('ax.text(0.03, 0.97, f"External ECFP4 Tmax\\n{tmax.min():.3f}–{tmax.max():.3f}", transform=ax.transAxes, va="top", fontsize=7)','ax.text(0.03, 0.05, f"External ECFP4 Tmax {tmax.min():.3f}–{tmax.max():.3f}", transform=ax.transAxes, va="bottom", fontsize=7)')
s=s.replace('ax.legend(loc="lower right", frameon=False)\npanel(ax, "B")','ax.legend(loc="lower left", bbox_to_anchor=(0.0, 0.10), frameon=False)\npanel(ax, "B")')
s=s.replace('figsize=(7.0, 6.2)','figsize=(7.2, 6.2)')
open('fig2.py','w').write(s)
print(s.count('bbox_to_anchor'), 'ECFP4 chemical space' in s)
