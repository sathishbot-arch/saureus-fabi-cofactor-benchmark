import pandas as pd
import numpy as np

OUT = "/workspace/abr-fabi-q1"

# 1. Clean GLU (crystallization additive) from rcsb_fabi_structures.csv inhibitors column
df_pdb = pd.read_csv(f"{OUT}/rcsb_fabi_structures.csv")
def clean_inh(s):
    if pd.isna(s) or not str(s).strip():
        return ""
    parts = [p.strip() for p in str(s).split(";") if p.strip() and not p.strip().startswith("GLU (")]
    return "; ".join(parts)

df_pdb["inhibitors"] = df_pdb["inhibitors"].apply(clean_inh)
df_pdb["has_inhibitor"] = df_pdb["inhibitors"].apply(lambda x: len(x) > 0)
df_pdb = df_pdb.sort_values(["has_cofactor", "has_inhibitor", "resolution_A"], ascending=[False, False, True])
df_pdb.to_csv(f"{OUT}/rcsb_fabi_structures.csv", index=False)

holo = df_pdb[df_pdb["has_cofactor"] & df_pdb["has_inhibitor"]]
print(f"Total RCSB FabI structures: {len(df_pdb)} | Holo (cofactor + inhibitor): {len(holo)}")
print(holo[["pdb_id", "resolution_A", "release_year", "cofactors", "inhibitors"]].head(10).to_string(index=False))

# 2. Inspect paired ChEMBL benchmark distributions & discordant cases
df_p = pd.read_csv(f"{OUT}/chembl_fabi_paired_ic50_mic.csv")
df_eq = df_p[df_p["has_exact_mic"]]
print("\n--- Paired Benchmark Distributions (n=184 all / n=134 exact MIC) ---")
for col in ["median_pIC50_Ki", "median_pMIC_all", "mw", "alogp", "tpsa"]:
    print(f"{col}: median={df_p[col].median():.2f} (IQR {df_p[col].quantile(0.25):.2f}-{df_p[col].quantile(0.75):.2f}), range=[{df_p[col].min():.2f}, {df_p[col].max():.2f}]")

# Potent enzyme inhibitors (pIC50 >= 6.5, i.e., IC50 <= ~316 nM) that have weak whole-cell MIC (> 16 ug/mL or censored)
potent = df_p[df_p["median_pIC50_Ki"] >= 6.5]
potent_weak_wc = potent[(potent["median_MIC_ug_mL_all"] >= 16.0) | (~potent["has_exact_mic"])]
print(f"Potent FabI inhibitors (pIC50 >= 6.5): {len(potent)} | Of which weak/censored whole-cell (MIC >= 16 ug/mL or censored): {len(potent_weak_wc)} ({100*len(potent_weak_wc)/max(len(potent),1):.1f}%)")
