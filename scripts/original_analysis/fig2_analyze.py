
import numpy as np, pandas as pd, math, re, json
from rdkit import Chem, DataStructs
from rdkit.Chem import rdFingerprintGenerator, Descriptors, rdMolDescriptors, Crippen
from scipy.stats import spearmanr, pearsonr, mannwhitneyu, wilcoxon
OUT="/workspace/abr-fabi-q1"
p=pd.read_csv(f"{OUT}/chembl_fabi_paired_ic50_mic.csv")
m=pd.read_csv(f"{OUT}/chembl_sa_mic_records_paired.csv")
mw=p.set_index("molecule_chembl_id").mw.to_dict()

def mic_uM(v,u,mid):
    v=float(v)
    if u in ("ug.mL-1","ug/mL"): return v/mw[mid]*1000
    if u=="nM": return v/1000
    return np.nan

MRSA_PAT=re.compile(r"\b(mrsa|methicillin[-\s]?resistant|oxacillin[-\s]?resistant|mdr|multi[-\s]?drug[-\s]?resistant|resistant|visa|vrsa|usa300|usa400|mw2|mu50|n315|col\b|atcc\s*33591|atcc\s*33592|atcc\s*43300|atcc\s*4330|atcc\s*700698|atcc\s*700699|baa-?44|baa-?1556|baa-?1717|wcu[h]?29|emsrsa|nctc\s*12493|vancomycin[-\s]?resistant|fluoroquinolone[-\s]?resistant|ciprofloxacin[-\s]?resistant|quinolone[-\s]?resistant|linezolid[-\s]?resistant|macrolide[-\s]?resistant|mupirocin[-\s]?resistant|nrs271|nrs38[2-5]|ccarm\s*3167)\b", re.I)
SUSC_PAT=re.compile(r"\b(mssa|methicillin[-\s]?susceptible|methicillin[-\s]?sensitive|susceptible|sensitive|atcc\s*29213|29213|atcc\s*25923|atcc\s*6538|atcc\s*6538p|atcc\s*13709|atcc\s*12600|atcc\s*9144|rn4220|newman|oxford|nctc\s*8325|8325-?4|fda\s*209p|smith|wood\s*46|sh1000|sa113|hg001|hg003)\b", re.I)
def cls(strain, desc):
    txt=f"{strain} {desc}"
    if MRSA_PAT.search(txt): return "mrsa_resistant"
    if SUSC_PAT.search(txt): return "susceptible"
    return "unspecified_sa"
m["strain_class"]=[cls(a,b) for a,b in zip(m.assay_strain.fillna(""), m.assay_desc.fillna(""))]
m["mic_uM"]=[mic_uM(v,u,mid) for v,u,mid in zip(m.standard_value,m.standard_units,m.molecule_chembl_id)]
m["mic_ug_mL"]=[float(v) if u=="ug.mL-1" else float(v)*mw[mid]/1000/1000*1000 for v,u,mid in zip(m.standard_value,m.standard_units,m.molecule_chembl_id)]
# ug/mL for nM: nM * MW / 1000
def to_ug(v,u,mid):
    v=float(v)
    if u=="ug.mL-1": return v
    if u=="nM": return v*1e-3*mw[mid]/1000*1000  # nM->uM (/1000), uM*MW/1000 = ug/mL
    return np.nan
m["mic_ug_mL"]=[to_ug(v,u,mid) for v,u,mid in zip(m.standard_value,m.standard_units,m.molecule_chembl_id)]
m["pMIC"]=-np.log10(m.mic_uM*1e-6)
m["rel"]=m.standard_relation.fillna("none")
m.to_csv(f"{OUT}/chembl_sa_mic_records_paired.csv", index=False)

print("relation x class"); print(pd.crosstab(m.rel, m.strain_class))
print("\nnull relation records sample:")
print(m[m.rel=="none"][["molecule_chembl_id","standard_value","standard_units","assay_strain","assay_desc"]].head(8).to_string())

# compound-level summary
rows=[]
for mid,g in m.groupby("molecule_chembl_id"):
    rels=set(g.rel)
    eq=g[g.rel=="="]
    rows.append({"molecule_chembl_id":mid, "rels":";".join(sorted(rels)),
                 "n_eq":len(eq),"n_gt":int((g.rel==">").sum()),"n_le":int((g.rel=="<=").sum()),"n_none":int((g.rel=="none").sum()),
                 "median_pMIC_eq": eq.pMIC.median() if len(eq) else np.nan,
                 "median_MIC_ug_eq": eq.mic_ug_mL.median() if len(eq) else np.nan,
                 "min_MIC_ug_eq": eq.mic_ug_mL.min() if len(eq) else np.nan,
                 "susc_pMIC_eq": eq[eq.strain_class=="susceptible"].pMIC.median() if (eq.strain_class=="susceptible").any() else np.nan,
                 "mrsa_pMIC_eq": eq[eq.strain_class=="mrsa_resistant"].pMIC.median() if (eq.strain_class=="mrsa_resistant").any() else np.nan,
                 "gt_pMIC_median": g[g.rel==">"].pMIC.median() if (g.rel==">").any() else np.nan,
                 "le_pMIC_median": g[g.rel=="<="].pMIC.median() if (g.rel=="<=").any() else np.nan,
                 "none_pMIC_median": g[g.rel=="none"].pMIC.median() if (g.rel=="none").any() else np.nan,
                 "susc_any": (g.strain_class=="susceptible").any(), "mrsa_any": (g.strain_class=="mrsa_resistant").any(),
                 })
c=pd.DataFrame(rows)
d=p.merge(c,on="molecule_chembl_id",how="left")
print("\nrels distribution"); print(d.rels.value_counts())

exact=d[d.n_eq>0]
print("\ncompounds with >=1 exact MIC:", len(exact))
rho,pr=spearmanr(exact.median_pIC50_Ki, exact.median_pMIC_eq); r,pp=pearsonr(exact.median_pIC50_Ki, exact.median_pMIC_eq)
print(f"exact rho={rho:.4f} p={pr:.2e} r={r:.4f} r2={r*r:.4f}")

# compare with previous columns
print("median diff vs saved median_pMIC_all (exact):", (exact.median_pMIC_eq-exact.median_pMIC_all).abs().max())

# potent failing, honest
pot=d[d.median_pIC50_Ki>=6.5]
print("\npotent",len(pot))
# failing = has exact MIC and median exact MIC >=16, OR only right-censored '>' with reported threshold >=16 (MIC > threshold)
pot_exact_fail = pot[(pot.n_eq>0)&(pot.median_MIC_ug_eq>=16)]
print("potent with exact MIC >=16:", len(pot_exact_fail))
print(pot_exact_fail[["molecule_chembl_id","median_pIC50_Ki","median_pMIC_eq","median_MIC_ug_eq","rels","mw","alogp","tpsa"]].to_string())
# potent with only censored
pot_noc = pot[pot.n_eq==0]
print("\npotent without exact MIC:", len(pot_noc))
print(pot_noc[["molecule_chembl_id","median_pIC50_Ki","rels","n_gt","n_le","gt_pMIC_median","le_pMIC_median","none_pMIC_median"]].to_string())

# right-censored '>' compounds: MIC is greater than reported value
gt_only=d[(d.n_eq==0)]
print("\nno-exact compounds by rels"); print(gt_only.rels.value_counts())
