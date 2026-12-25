
s=open('fig4.py').read()
s=s.replace('"ΔpActivity: scaffold-cluster 95% CI"','"ΔpActivity: scaffold-cluster 95% CI"')
s=s.replace('ax.set_title(title)','ax.set_title(title, fontsize=7.6)')
s=s.replace('"Endpoint, record and mass sensitivity"','"Sensitivity of ΔpActivity D vs C"')
s=s.replace('figsize=(7.3, 6.6)','figsize=(7.5, 6.8)')
s=s.replace('fig.tight_layout(w_pad=2.4, h_pad=1.6)','fig.tight_layout(w_pad=3.0, h_pad=1.6)\nfig.subplots_adjust(left=0.30, right=0.98)')
open('fig4.py','w').write(s)
