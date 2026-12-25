
import numpy as np, pandas as pd, math, re
from rdkit import Chem, DataStructs
from rdkit.Chem import rdFingerprintGenerator, Descriptors, rdMolDescriptors, Crippen
from scipy.stats import spearmanr, pearsonr, mannwhitneyu, wilcoxon
OUT="/workspace/abr-fabi-q1"
p=pd.read_csv(f"{OUT}/chembl_fabi_paired_ic50_mic.csv")
m=pd.read_csv(f"{OUT}/chembl_sa_mic_records_paired.csv")
mw=p.set_index("molecule_chembl_id").mw.to_dict()
def to_ug(v,u,mid):
    v=float(v)
    if u=="ug.mL-1": return v
    if u=="nM": return v*mw[mid]/1e6
    return np.nan
m["mic_ug_mL"]=[to_ug(v,u,mid) for v,u,mid in zip(m.standard_value,m.standard_units,m.molecule_chembl_id)]
m["rel"]=m.standard_relation.fillna("none")

# strain classification v2: strain name first; description only if strain blank
def norm(s): return re.sub(r"\s+"," ",str(s).lower()).strip()
RES=re.compile(r"(mrsa|methicillin[- ]resistant|resistant|\bvisa\b|vrsa|usa300|usa400|mu50|n315|atcc ?33591|atcc ?33592|atcc ?43300|atcc ?4330|nrs ?2|nrs ?3|ccarm|om ?481|om ?584)")
SUS=re.compile(r"(mssa|susceptible|sensitive|atcc ?29213|^29213$|atcc ?25923|atcc ?6538|rn4220|newman|oxford|cip ?54)")
def cls2(strain, desc):
    s=norm(strain) if pd.notna(strain) and str(strain).strip() else ""
    d=norm(desc)
    if s:
        if RES.search(s): return "mrsa_resistant"
        if SUS.search(s): return "susceptible"
        return "unspecified_sa"
    if RES.search(d): return "mrsa_resistant"
    if SUS.search(d): return "susceptible"
    return "unspecified_sa"
m["cls_old"]=m.strain_class
m["cls2"]=[cls2(a,b) for a,b in zip(m.assay_strain,m.assay_desc)]
print("changes old->new:", (m.cls_old!=m.cls2).sum())
ch=m[m.cls_old!=m.cls2][["assay_strain","assay_desc","cls_old","cls2"]].drop_duplicates()
pd.set_option("display.max_colwidth",140); pd.set_option("display.width",250)
print(ch.to_string())
print("\nblank strain descriptions:")
print(m[m.assay_strain.isna()|(m.assay_strain.astype(str).str.strip()=="")][["assay_desc","cls2"]].drop_duplicates().to_string())
print("\nunspecified strains:")
print(m[m.cls2=="unspecified_sa"].assay_strain.value_counts().to_string())
m.to_csv(f"{OUT}/chembl_sa_mic_records_paired.csv", index=False)
