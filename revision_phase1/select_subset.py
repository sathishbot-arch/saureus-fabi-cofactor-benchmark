import pandas as pd, numpy as np, os
P='pkg/ABR_FabI_JCIM_Data_Package/'
f=pd.read_csv('../gate2_abr/gate2_chembl134_abr_features.csv')
paired=pd.read_csv('../chembl_fabi_paired_ic50_mic.csv')
rng=np.random.default_rng(42)
rows=[]
act=f[f.is_active==1].sort_values('molecule_chembl_id')
ina=f[f.is_active==0].sort_values('molecule_chembl_id')
# stratify actives by MW tertiles
for lab,df,k in [('active',act,9),('inactive',ina,6)]:
    df=df[df.mw<=700]
    idx=rng.choice(len(df), size=k, replace=False)
    for i in sorted(idx):
        r=df.iloc[i]; rows.append(dict(ligand_id=r.molecule_chembl_id, stratum=lab, mw=r.mw, pMIC=r.pMIC))
hi=f[f.mw>700]
for _,r in hi.iterrows(): rows.append(dict(ligand_id=r.molecule_chembl_id, stratum='high_MW_gt700', mw=r.mw, pMIC=r.pMIC))
ext=pd.read_csv('../acs_omega_2026_external_test.csv')
for _,r in ext.iterrows():
    lid={'Chloramphenicol':'Chloramphenicol'}.get(r.compound_id, r.compound_id)
    rows.append(dict(ligand_id=lid, stratum='external_'+str(r.compound_id), mw=r.calc_mw, pMIC=r.atcc29213_pMIC))
s=pd.DataFrame(rows)
s['pdbqt_exists']=[os.path.exists(P+f'ligands/{l}.pdbqt') for l in s.ligand_id]
print(s.to_string()); print(len(s))
s.to_csv('exhaustiveness_subset.csv', index=False)
print(ext[['compound_id','compound_name']].to_string())
