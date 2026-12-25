
import numpy as np, pandas as pd, math, re, json
from rdkit import Chem, DataStructs
from rdkit.Chem import rdFingerprintGenerator, Descriptors, rdMolDescriptors, Crippen
from scipy.stats import spearmanr, pearsonr, mannwhitneyu, wilcoxon
OUT="/workspace/abr-fabi-q1"
p=pd.read_csv(f"{OUT}/chembl_fabi_paired_ic50_mic.csv")
m=pd.read_csv(f"{OUT}/chembl_sa_mic_records_paired.csv")
mwmap=p.set_index("molecule_chembl_id").mw.to_dict()

def to_ug(v,u,mid):
    try: v=float(v)
    except: return np.nan
    if u=="ug.mL-1": return v
    if u=="nM": return v*mwmap[mid]/1e6
    return np.nan
m["mic_ug_mL"]=[to_ug(v,u,mid) for v,u,mid in zip(m.standard_value,m.standard_units,m.molecule_chembl_id)]
m["mic_uM"]=m.mic_ug_mL/m.molecule_chembl_id.map(mwmap)*1000
m["pMIC"]=-np.log10(m.mic_uM*1e-6)
m["rel"]=m.standard_relation.fillna("none")

SUSC_STRAINS={"29213","atcc 29213","atcc29213","atcc 25923","atcc25923","atcc 6538","atcc 6538p","atcc 9144","rn4220","newman","cip54.146","540","543"}
RES_STRAINS={"43300","atcc 43300","atcc43300","rosenbach atcc 43300","atcc 4330","atcc 33591","atcc33591","atcc 33592","usa300","n315","nrs271","nrs382","nrs384","nrs385","ccarm 3167","ccarm3167","ccarm 3505","om481","clinical isolate om481","om584","clinical isolate om584","481","490","504","509","509 michigan","510","525","547","555","934335"}
def cls(strain, desc):
    s = "" if pd.isna(strain) else re.sub(r"\s+"," ",str(strain).lower()).strip()
    d = "" if pd.isna(desc) else str(desc).lower()
    if s:
        if s in SUSC_STRAINS: return "susceptible"
        if s in RES_STRAINS: return "mrsa_resistant"
        return "unspecified_sa"
    if "methicillin-resistant" in d or "resistant" in d: return "mrsa_resistant"
    if "methicillin-susceptible" in d or "methicillin-sensitive" in d or "oxford" in d: return "susceptible"
    return "unspecified_sa"
m["strain_class_v2"]=[cls(a,b) for a,b in zip(m.assay_strain,m.assay_desc)]
m["fabi_overexpr"]=m.assay_desc.fillna("").str.contains("over-expressing FabI|::fabi", case=False)
m["resistance_selection"]=m.assay_desc.fillna("").str.contains("resistance selection|passages", case=False)
print(pd.crosstab(m.cls_old, m.strain_class_v2))
print("FabI overexpr records:", m.fabi_overexpr.sum(), " resistance selection:", m.resistance_selection.sum())
m.to_csv(f"{OUT}/chembl_sa_mic_records_paired.csv", index=False)

# ---------- compound-level table ----------
rows=[]
for mid,g in m.groupby("molecule_chembl_id"):
    base=g[~g.fabi_overexpr]  # exclude target-overexpression assays from potency aggregation
    eq=base[base.rel=="="]
    gt=base[base.rel==">"]
    le=base[base.rel=="<="]
    se=eq[eq.strain_class_v2=="susceptible"]; me=eq[eq.strain_class_v2=="mrsa_resistant"]
    rows.append(dict(molecule_chembl_id=mid,
        rels=";".join(sorted(set(g.rel))), n_eq=len(eq), n_gt=len(gt), n_le=len(le),
        pMIC_eq=eq.pMIC.median() if len(eq) else np.nan,
        MIC_ug_eq=eq.mic_ug_mL.median() if len(eq) else np.nan,
        pMIC_susc_eq=se.pMIC.median() if len(se) else np.nan,
        pMIC_mrsa_eq=me.pMIC.median() if len(me) else np.nan,
        MIC_susc_ug_eq=se.mic_ug_mL.median() if len(se) else np.nan,
        MIC_mrsa_ug_eq=me.mic_ug_mL.median() if len(me) else np.nan,
        pMIC_gt_bound=gt.pMIC.max() if len(gt) else np.nan,  # MIC > value => pMIC < bound; use max bound? keep median
        pMIC_gt_median=gt.pMIC.median() if len(gt) else np.nan,
        MIC_gt_median_ug=gt.mic_ug_mL.median() if len(gt) else np.nan,
        pMIC_le_median=le.pMIC.median() if len(le) else np.nan,
        susc_any=(base.strain_class_v2=="susceptible").any(), mrsa_any=(base.strain_class_v2=="mrsa_resistant").any(),
        has_fabi_overexpr=bool(g.fabi_overexpr.any()),
    ))
c=pd.DataFrame(rows)
d=p.merge(c,on="molecule_chembl_id",how="left")

exact=d[d.n_eq>0].copy()
print("\nexact compounds", len(exact), " (saved has_exact_mic:", p.has_exact_mic.sum(), ")")
rho,prho=spearmanr(exact.median_pIC50_Ki, exact.pMIC_eq); r,pr=pearsonr(exact.median_pIC50_Ki, exact.pMIC_eq)
print(f"Panel A exact: rho={rho:.4f} (p={prho:.2e}), r={r:.4f}, r2={r*r:.4f}, unexplained={1-r*r:.4f}")
# compare with saved
print("max abs diff vs saved median_pMIC_all:", (exact.pMIC_eq-exact.median_pMIC_all).abs().max())

# Panel A categories
def cat(row):
    s=pd.notna(row.pMIC_susc_eq); r_=pd.notna(row.pMIC_mrsa_eq)
    if s and r_: return "both"
    if s: return "susceptible_only"
    if r_: return "mrsa_only"
    return "unspecified_only"
exact["panelA_cat"]=exact.apply(cat,axis=1)
print(exact.panelA_cat.value_counts())

right=d[(d.n_eq==0)&(d.n_gt>0)]
left=d[(d.n_eq==0)&(d.n_gt==0)&(d.n_le>0)]
print("right-censored (>) only compounds:", len(right), " left-censored (<=) only:", len(left))

# potent failing
pot=exact[exact.median_pIC50_Ki>=6.5]
fail=pot[pot.MIC_ug_eq>=16]
print("\npotent exact (>=6.5):", len(pot), " failing MIC>=16:", len(fail))
print(fail[["molecule_chembl_id","median_pIC50_Ki","pMIC_eq","MIC_ug_eq","panelA_cat","mw","alogp","tpsa","bemis_murcko_scaffold"]].to_string())
# check using best MIC or min
print("left-censored potent:", left[left.median_pIC50_Ki>=6.5].molecule_chembl_id.tolist())

# dual strain
dual=exact[exact.pMIC_susc_eq.notna() & exact.pMIC_mrsa_eq.notna()].copy()
dual["delta"]=dual.pMIC_mrsa_eq-dual.pMIC_susc_eq
print("\ndual-strain exact compounds:", len(dual), " (saved incl censored: 49)")
print(f"delta pMIC (MRSA - susc): median={dual.delta.median():.3f}, mean={dual.delta.mean():.3f}, IQR {dual.delta.quantile(.25):.3f}..{dual.delta.quantile(.75):.3f}")
print("within ±0.5:", (dual.delta.abs()<=0.5).sum(), " MRSA weaker (<-0.5):", (dual.delta<-0.5).sum(), " MRSA stronger (>0.5):", (dual.delta>0.5).sum())
w,pw=wilcoxon(dual.pMIC_mrsa_eq, dual.pMIC_susc_eq)
rd,prd=spearmanr(dual.pMIC_susc_eq, dual.pMIC_mrsa_eq)
print(f"Wilcoxon p={pw:.3g}; Spearman susc vs mrsa rho={rd:.3f}")
# also include compounds whose susceptible/mrsa values are left-censored?
print("dual incl any relation (saved def) check:")

d.to_csv(f"{OUT}/fig2_compound_table.csv", index=False)

# ---------- NP SMILES & Tanimoto ----------
nps = {
 "GDL05": ("Kaurenoic acid", "C[C@@]12CCC[C@@]([C@H]1CC[C@]34[C@H]2CC[C@H](C3)C(=C)C4)(C)C(=O)O", 73062),
 "GDL22": ("Botogenin", "C[C@@H]1CC[C@@]2([C@H]([C@H]3[C@@H](O2)C[C@@H]4[C@@]3(C(=O)C[C@H]5[C@H]4CC=C6[C@@]5(CC[C@@H](C6)O)C)C)C)OC1", 20054922),
 "GDL09": ("Taxoquinone", "CC(C)C1=C(C2=C(C(=O)C1=O)C3(CCCC(C3CC2O)(C)C)C)O", 99965),
 "GDL25": ("Hecogenin acetate", "C[C@@H]1CC[C@@]2([C@H]([C@H]3[C@@H](O2)C[C@@H]4[C@@]3(C(=O)C[C@H]5[C@H]4CC[C@@H]6[C@@]5(CC[C@@H](C6)OC(=O)C)C)C)C)OC1", 101906),
 "Chloramphenicol": ("Chloramphenicol", "C1=CC(=CC=C1[C@H]([C@@H](CO)NC(=O)C(Cl)Cl)O)[N+](=O)[O-]", 5959),
}
gen=rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
def fp(s):
    mol=Chem.MolFromSmiles(s); return gen.GetFingerprint(mol), mol
bench_ids=d.molecule_chembl_id.tolist()
bench_fps=[fp(s)[0] for s in d.canonical_smiles]
fabi=pd.read_csv(f"{OUT}/chembl_fabi_ic50.csv")
fabi_u=fabi.drop_duplicates("molecule_chembl_id")
fabi_fps=[fp(s)[0] for s in fabi_u.canonical_smiles]
print("\nNP Tanimoto (ECFP4 r2 2048):")
npinfo={}
for k,(nm,s,cid) in nps.items():
    f,mol=fp(s)
    sims=np.array(DataStructs.BulkTanimotoSimilarity(f, bench_fps))
    sims2=np.array(DataStructs.BulkTanimotoSimilarity(f, fabi_fps))
    j=int(sims.argmax()); j2=int(sims2.argmax())
    npinfo[k]=dict(name=nm, smiles=Chem.MolToSmiles(mol), cid=cid,
        mw=Descriptors.MolWt(mol), clogp=Crippen.MolLogP(mol), tpsa=rdMolDescriptors.CalcTPSA(mol),
        Tmax_paired184=float(sims.max()), nn_paired=bench_ids[j], nn_paired_smiles=d.canonical_smiles.iloc[j],
        Tmax_fabi370=float(sims2.max()), nn_fabi=fabi_u.molecule_chembl_id.iloc[j2],
        median_sim_paired=float(np.median(sims)))
    print(f"{k} {nm}: Tmax(184)={sims.max():.3f} nn={bench_ids[j]} | Tmax(370 FabI)={sims2.max():.3f} nn={fabi_u.molecule_chembl_id.iloc[j2]} | MW={Descriptors.MolWt(mol):.1f} cLogP={Crippen.MolLogP(mol):.2f} TPSA={rdMolDescriptors.CalcTPSA(mol):.1f}")
# internal NN similarity of benchmark (leave-one-out) for context
loo=[]
for i,f in enumerate(bench_fps):
    s=DataStructs.BulkTanimotoSimilarity(f, bench_fps); s[i]=-1; loo.append(max(s))
loo=np.array(loo)
print(f"Benchmark internal LOO Tmax: median={np.median(loo):.3f}, IQR {np.quantile(loo,.25):.3f}-{np.quantile(loo,.75):.3f}, min={loo.min():.3f}")
json.dump({"np":npinfo,"loo_median":float(np.median(loo))}, open(f"{OUT}/fig2_np_tanimoto.json","w"), indent=1)

# ---------- Panel D ----------
exact["grp"]=np.where(exact.median_pIC50_Ki>=6.5, np.where(exact.MIC_ug_eq>=16, "potent_failing", "potent_active"), "not_potent")
print("\nPanel D groups:", exact.grp.value_counts().to_dict())
# include left-censored potent actives?
A=exact[exact.grp=="potent_active"]; F=exact[exact.grp=="potent_failing"]
for col in ["alogp","tpsa","mw","hbd","hba","rotb"]:
    u,pu=mannwhitneyu(F[col], A[col], alternative="two-sided")
    print(f"{col}: active median={A[col].median():.2f} (n={len(A)}), failing median={F[col].median():.2f} (n={len(F)}), MWU U={u:.1f}, p={pu:.4f}")
for k,v in npinfo.items():
    print(k, v["name"], f"cLogP={v['clogp']:.2f} TPSA={v['tpsa']:.1f} MW={v['mw']:.1f}")
