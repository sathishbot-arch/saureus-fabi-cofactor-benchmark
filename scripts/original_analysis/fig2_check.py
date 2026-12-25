
import numpy as np, pandas as pd, math, json
from rdkit import Chem, DataStructs
from rdkit.Chem import rdFingerprintGenerator, Descriptors, rdMolDescriptors
from scipy.stats import spearmanr, pearsonr, mannwhitneyu, wilcoxon
OUT="/workspace/abr-fabi-q1"
p = pd.read_csv(f"{OUT}/chembl_fabi_paired_ic50_mic.csv")
print(p.shape)
print(p[["has_exact_mic","strain_classes"]].value_counts())
print("exact:", p.has_exact_mic.sum())
print(p.columns.tolist())
for col in ["median_pMIC_susceptible","median_pMIC_mrsa_resistant"]:
    print(col, p[col].notna().sum(), p[p.has_exact_mic][col].notna().sum())

ex = p[p.has_exact_mic]
print("\nexact by strain class combos:")
print(ex.strain_classes.value_counts())

# The 7 failing: potent pIC50>=6.5 & (MIC>=16 or censored) among 184
pot = p[p.median_pIC50_Ki>=6.5]
fail = pot[(pot.median_MIC_ug_mL_all>=16.0)|(~pot.has_exact_mic)]
print("\npotent", len(pot), "fail", len(fail))
print(fail[["molecule_chembl_id","median_pIC50_Ki","median_pMIC_all","median_MIC_ug_mL_all","has_exact_mic","n_mic_records_exact","strain_classes","mw","alogp","tpsa"]].to_string())

act = pot[~((pot.median_MIC_ug_mL_all>=16.0)|(~pot.has_exact_mic))]
print("\nactive potent", len(act), "of which exact", act.has_exact_mic.sum())

# censored compounds
cen = p[~p.has_exact_mic]
print("\ncensored compounds", len(cen))
print(cen[["molecule_chembl_id","median_pIC50_Ki","median_pMIC_all","median_MIC_ug_mL_all","n_mic_records_all"]].head(10).to_string())

# relations in mic raw? check if we have record-level file
import os
print(os.listdir(OUT))
