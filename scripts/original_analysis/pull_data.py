import csv
import json
import math
import re
import time
from collections import Counter, defaultdict
import requests
import pandas as pd
import numpy as np
from scipy.stats import spearmanr, pearsonr
from rdkit import Chem
from rdkit.Chem import Descriptors, rdMolDescriptors
from rdkit.Chem.Scaffolds import MurckoScaffold

OUT_DIR = "/workspace/abr-fabi-q1"
SESSION = requests.Session()
SESSION.headers.update({"Accept": "application/json", "User-Agent": "ABR-FabI-Benchmark/1.0"})

def fetch_json(url, params=None, retries=4):
    for attempt in range(retries):
        try:
            r = SESSION.get(url, params=params, timeout=45)
            if r.status_code == 200:
                return r.json()
            if r.status_code in (429, 500, 502, 503, 504):
                time.sleep(2 ** attempt)
                continue
            r.raise_for_status()
        except Exception as e:
            if attempt == retries - 1:
                raise
            time.sleep(2 ** attempt)
    raise RuntimeError(f"Failed to fetch {url}")

# ==========================================
# PART 1: ChEMBL S. aureus FabI (CHEMBL3994)
# ==========================================
print("--- Pulling ChEMBL CHEMBL3994 IC50 & Ki activities ---")
fabi_raw = []
for stype in ["IC50", "Ki"]:
    offset = 0
    limit = 500
    while True:
        data = fetch_json(
            "https://www.ebi.ac.uk/chembl/api/data/activity.json",
            params={
                "target_chembl_id": "CHEMBL3994",
                "standard_type": stype,
                "limit": limit,
                "offset": offset,
            },
        )
        acts = data.get("activities", [])
        fabi_raw.extend(acts)
        if not data.get("page_meta", {}).get("next"):
            break
        offset += limit

print(f"Total raw CHEMBL3994 IC50/Ki records fetched: {len(fabi_raw)}")

# Clean to exact '=' relations and molar units (nM, uM)
fabi_clean = []
for a in fabi_raw:
    mol_id = a.get("molecule_chembl_id")
    smiles = a.get("canonical_smiles")
    rel = a.get("standard_relation")
    val = a.get("standard_value")
    units = a.get("standard_units")
    stype = a.get("standard_type")
    if not mol_id or not smiles or val is None:
        continue
    try:
        v = float(val)
    except ValueError:
        continue
    if v <= 0:
        continue
    if rel != "=":
        continue
    # Convert to nM and pActivity
    if units == "nM":
        val_nm = v
    elif units in ("uM", "µM"):
        val_nm = v * 1000.0
    elif units == "mM":
        val_nm = v * 1e6
    elif units == "M":
        val_nm = v * 1e9
    else:
        continue
    p_act = -math.log10(val_nm * 1e-9)
    fabi_clean.append({
        "activity_id": a.get("activity_id"),
        "molecule_chembl_id": mol_id,
        "canonical_smiles": smiles,
        "standard_type": stype,
        "standard_relation": rel,
        "standard_value_nM": round(val_nm, 4),
        "pActivity": round(p_act, 4),
        "pchembl_value": a.get("pchembl_value"),
        "assay_chembl_id": a.get("assay_chembl_id"),
        "assay_description": a.get("assay_description"),
        "document_chembl_id": a.get("document_chembl_id"),
        "document_year": a.get("document_year"),
    })

df_fabi = pd.DataFrame(fabi_clean)
df_fabi.to_csv(f"{OUT_DIR}/chembl_fabi_ic50.csv", index=False)
unique_mols = sorted(df_fabi["molecule_chembl_id"].unique().tolist())
print(f"Cleaned exact '=' FabI IC50/Ki records: {len(df_fabi)} | Unique molecules: {len(unique_mols)}")
print("Breakdown by standard_type:", df_fabi["standard_type"].value_counts().to_dict())

# ==========================================
# PART 1B: Pull S. aureus whole-cell MIC for those unique molecules
# ==========================================
print("--- Pulling S. aureus MIC records for FabI molecules ---")
mic_raw = []
batch_size = 40
for i in range(0, len(unique_mols), batch_size):
    batch = unique_mols[i:i+batch_size]
    ids_str = ",".join(batch)
    offset = 0
    while True:
        data = fetch_json(
            "https://www.ebi.ac.uk/chembl/api/data/activity.json",
            params={
                "molecule_chembl_id__in": ids_str,
                "standard_type": "MIC",
                "limit": 500,
                "offset": offset,
            },
        )
        acts = data.get("activities", [])
        for a in acts:
            org = (a.get("assay_organism") or "") + " " + (a.get("target_organism") or "") + " " + (a.get("target_pref_name") or "")
            if "staphylococcus aureus" in org.lower() or "s. aureus" in (a.get("assay_description") or "").lower():
                mic_raw.append(a)
        if not data.get("page_meta", {}).get("next"):
            break
        offset += 500

print(f"Total raw S. aureus MIC records for FabI molecules: {len(mic_raw)}")

# Fetch assay strain info for unique assay_chembl_ids in mic_raw
mic_assay_ids = sorted({a.get("assay_chembl_id") for a in mic_raw if a.get("assay_chembl_id")})
assay_meta = {}
for i in range(0, len(mic_assay_ids), 50):
    batch = mic_assay_ids[i:i+50]
    data = fetch_json(
        "https://www.ebi.ac.uk/chembl/api/data/assay.json",
        params={"assay_chembl_id__in": ",".join(batch), "limit": 100},
    )
    for asy in data.get("assays", []):
        assay_meta[asy["assay_chembl_id"]] = {
            "assay_strain": asy.get("assay_strain") or "",
            "assay_organism": asy.get("assay_organism") or "",
            "description": asy.get("description") or "",
        }

# Compute molecular properties & Bemis-Murcko scaffolds with RDKit for all unique_mols
mol_smiles_map = df_fabi.groupby("molecule_chembl_id")["canonical_smiles"].first().to_dict()
mol_props = {}
for mid, smi in mol_smiles_map.items():
    m = Chem.MolFromSmiles(smi)
    if m is not None:
        mw = Descriptors.MolWt(m)
        alogp = Descriptors.MolLogP(m)
        tpsa = rdMolDescriptors.CalcTPSA(m)
        hbd = rdMolDescriptors.CalcNumHBD(m)
        hba = rdMolDescriptors.CalcNumHBA(m)
        rotb = rdMolDescriptors.CalcNumRotatableBonds(m)
        try:
            scaf = MurckoScaffold.MurckoScaffoldSmiles(mol=m, includeChirality=False)
        except Exception:
            scaf = ""
    else:
        mw = alogp = tpsa = hbd = hba = rotb = np.nan
        scaf = ""
    mol_props[mid] = {
        "canonical_smiles": smi,
        "mw": round(mw, 2) if not pd.isna(mw) else np.nan,
        "alogp": round(alogp, 3) if not pd.isna(alogp) else np.nan,
        "tpsa": round(tpsa, 2) if not pd.isna(tpsa) else np.nan,
        "hbd": hbd,
        "hba": hba,
        "rotb": rotb,
        "bemis_murcko_scaffold": scaf,
    }

# Classify S. aureus MIC strains
MRSA_PAT = re.compile(
    r"\b(mrsa|methicillin[-\s]?resistant|oxacillin[-\s]?resistant|mdr|multi[-\s]?drug[-\s]?resistant|"
    r"resistant|visa|vrsa|usa300|usa400|mw2|mu50|n315|col\b|atcc\s*33591|atcc\s*33592|atcc\s*43300|"
    r"atcc\s*700698|atcc\s*700699|baa-?44|baa-?1556|baa-?1717|wcu[h]?29|emsrsa|nctc\s*12493|"
    r"vancomycin[-\s]?resistant|fluoroquinolone[-\s]?resistant|ciprofloxacin[-\s]?resistant|"
    r"quinolone[-\s]?resistant|linezolid[-\s]?resistant|macrolide[-\s]?resistant|mupirocin[-\s]?resistant)\b",
    re.I,
)
SUSC_PAT = re.compile(
    r"\b(mssa|methicillin[-\s]?susceptible|methicillin[-\s]?sensitive|susceptible|sensitive|"
    r"atcc\s*29213|atcc\s*25923|atcc\s*6538|atcc\s*6538p|atcc\s*13709|atcc\s*12600|atcc\s*9144|"
    r"rn4220|newman|oxford|nctc\s*8325|8325-?4|fda\s*209p|smith|wood\s*46|sh1000|sa113|hg001|hg003)\b",
    re.I,
)

def classify_strain(strain, desc):
    txt = f"{strain} {desc}"
    if MRSA_PAT.search(txt):
        return "mrsa_resistant"
    if SUSC_PAT.search(txt):
        return "susceptible"
    return "unspecified_sa"

mic_clean = []
unit_counts = Counter()
for a in mic_raw:
    mol_id = a.get("molecule_chembl_id")
    val = a.get("standard_value")
    units = a.get("standard_units") or ""
    rel = a.get("standard_relation") or ""
    if not mol_id or val is None:
        continue
    try:
        v = float(val)
    except ValueError:
        continue
    if v <= 0:
        continue
    unit_counts[units] += 1
    mw = mol_props.get(mol_id, {}).get("mw", np.nan)
    mic_ug_ml = np.nan
    mic_uM = np.nan
    if units in ("ug.mL-1", "ug/ml", "ug/mL", "mg.L-1"):
        mic_ug_ml = v
        if not pd.isna(mw) and mw > 0:
            mic_uM = (v / mw) * 1000.0
    elif units in ("uM", "µM", "uM/L"):
        mic_uM = v
        if not pd.isna(mw) and mw > 0:
            mic_ug_ml = (v * mw) / 1000.0
    elif units == "nM":
        mic_uM = v / 1000.0
        if not pd.isna(mw) and mw > 0:
            mic_ug_ml = (mic_uM * mw) / 1000.0
    elif units == "mM":
        mic_uM = v * 1000.0
        if not pd.isna(mw) and mw > 0:
            mic_ug_ml = (mic_uM * mw) / 1000.0
    else:
        continue
    if pd.isna(mic_uM) or mic_uM <= 0:
        continue
    pmic = -math.log10(mic_uM * 1e-6)
    am = assay_meta.get(a.get("assay_chembl_id"), {})
    strain = am.get("assay_strain", "")
    desc = am.get("description", "") or (a.get("assay_description") or "")
    sclass = classify_strain(strain, desc)
    mic_clean.append({
        "molecule_chembl_id": mol_id,
        "standard_relation": rel,
        "orig_value": v,
        "orig_units": units,
        "mic_ug_mL": round(mic_ug_ml, 4) if not pd.isna(mic_ug_ml) else np.nan,
        "mic_uM": round(mic_uM, 4),
        "pMIC": round(pmic, 4),
        "strain_class": sclass,
        "assay_strain": strain,
        "assay_chembl_id": a.get("assay_chembl_id"),
    })

df_mic = pd.DataFrame(mic_clean)
print("MIC units seen:", dict(unit_counts))
print(f"Standardized S. aureus MIC records: {len(df_mic)} | Unique mols with ANY MIC: {df_mic['molecule_chembl_id'].nunique()}")
print("MIC relation counts:", df_mic["standard_relation"].value_counts().to_dict())
print("MIC strain_class counts:", df_mic["strain_class"].value_counts().to_dict())

# Build paired dataset: 1 row per compound that has BOTH FabI exact IC50/Ki AND S. aureus MIC
# Keep track of exact '=' MIC vs all reported MIC (including '>' censored inactive compounds)
df_mic_exact = df_mic[df_mic["standard_relation"] == "="]
print(f"Unique mols with exact '=' MIC: {df_mic_exact['molecule_chembl_id'].nunique()}")

paired_rows = []
for mol_id, grp_f in df_fabi.groupby("molecule_chembl_id"):
    grp_m_all = df_mic[df_mic["molecule_chembl_id"] == mol_id]
    if grp_m_all.empty:
        continue
    grp_m_eq = grp_m_all[grp_m_all["standard_relation"] == "="]
    # Prefer exact '=' MIC if available, otherwise mark censored
    use_m = grp_m_eq if not grp_m_eq.empty else grp_m_all
    has_exact_mic = not grp_m_eq.empty

    susc_all = use_m[use_m["strain_class"] == "susceptible"]
    mrsa_all = use_m[use_m["strain_class"] == "mrsa_resistant"]
    unsp_all = use_m[use_m["strain_class"] == "unspecified_sa"]

    # Enzyme stats (IC50 and Ki combined as pActivity, plus IC50-only)
    ic50_only = grp_f[grp_f["standard_type"] == "IC50"]
    ki_only = grp_f[grp_f["standard_type"] == "Ki"]

    strains = sorted({s for s in grp_m_all["assay_strain"].tolist() if s})
    sclasses = sorted(grp_m_all["strain_class"].unique().tolist())

    p = mol_props[mol_id]
    paired_rows.append({
        "molecule_chembl_id": mol_id,
        "canonical_smiles": p["canonical_smiles"],
        "bemis_murcko_scaffold": p["bemis_murcko_scaffold"],
        "mw": p["mw"],
        "alogp": p["alogp"],
        "tpsa": p["tpsa"],
        "hbd": p["hbd"],
        "hba": p["hba"],
        "rotb": p["rotb"],
        "n_fabi_records": len(grp_f),
        "fabi_types": ";".join(sorted(grp_f["standard_type"].unique())),
        "median_pIC50_Ki": round(grp_f["pActivity"].median(), 4),
        "best_pIC50_Ki": round(grp_f["pActivity"].max(), 4),
        "median_pIC50": round(ic50_only["pActivity"].median(), 4) if not ic50_only.empty else np.nan,
        "median_pKi": round(ki_only["pActivity"].median(), 4) if not ki_only.empty else np.nan,
        "n_mic_records_all": len(grp_m_all),
        "n_mic_records_exact": len(grp_m_eq),
        "has_exact_mic": has_exact_mic,
        "median_pMIC_all": round(use_m["pMIC"].median(), 4),
        "best_pMIC_all": round(use_m["pMIC"].max(), 4),
        "median_MIC_ug_mL_all": round(use_m["mic_ug_mL"].median(), 4),
        "median_pMIC_susceptible": round(susc_all["pMIC"].median(), 4) if not susc_all.empty else np.nan,
        "best_pMIC_susceptible": round(susc_all["pMIC"].max(), 4) if not susc_all.empty else np.nan,
        "median_pMIC_mrsa_resistant": round(mrsa_all["pMIC"].median(), 4) if not mrsa_all.empty else np.nan,
        "best_pMIC_mrsa_resistant": round(mrsa_all["pMIC"].max(), 4) if not mrsa_all.empty else np.nan,
        "strain_classes": ";".join(sclasses),
        "assay_strains": ";".join(strains[:10]),
    })

df_paired = pd.DataFrame(paired_rows)
df_paired.to_csv(f"{OUT_DIR}/chembl_fabi_paired_ic50_mic.csv", index=False)

print("\n=== PAIRED BENCHMARK SUMMARY ===")
print(f"Total FabI exact IC50/Ki records: {len(df_fabi)}")
print(f"Total unique FabI compounds: {len(unique_mols)}")
print(f"Total paired compounds (FabI IC50/Ki + ANY S. aureus MIC): {len(df_paired)}")
df_p_eq = df_paired[df_paired["has_exact_mic"]]
print(f"Total paired compounds with EXACT '=' MIC: {len(df_p_eq)}")
print(f"Paired compounds with susceptible MIC (all / exact): {df_paired['median_pMIC_susceptible'].notna().sum()} / {df_p_eq['median_pMIC_susceptible'].notna().sum()}")
print(f"Paired compounds with MRSA/resistant MIC (all / exact): {df_paired['median_pMIC_mrsa_resistant'].notna().sum()} / {df_p_eq['median_pMIC_mrsa_resistant'].notna().sum()}")
both_sm = df_paired[df_paired["median_pMIC_susceptible"].notna() & df_paired["median_pMIC_mrsa_resistant"].notna()]
print(f"Paired compounds with BOTH susceptible AND MRSA/resistant MIC: {len(both_sm)}")
print(f"Unique Bemis-Murcko scaffolds (all paired): {df_paired['bemis_murcko_scaffold'].nunique()}")
print(f"Unique Bemis-Murcko scaffolds (exact MIC paired): {df_p_eq['bemis_murcko_scaffold'].nunique()}")
print(f"Unique Bemis-Murcko scaffolds (all FabI compounds): {len(set(p['bemis_murcko_scaffold'] for p in mol_props.values()))}")

# Correlations
for label, sub, col in [
    ("ALL paired (median pIC50/Ki vs median pMIC_all)", df_paired, "median_pMIC_all"),
    ("EXACT MIC paired (median pIC50/Ki vs median pMIC_all)", df_p_eq, "median_pMIC_all"),
    ("EXACT MIC susceptible (median pIC50/Ki vs median pMIC_susc)", df_p_eq[df_p_eq["median_pMIC_susceptible"].notna()], "median_pMIC_susceptible"),
    ("EXACT MIC MRSA/resistant (median pIC50/Ki vs median pMIC_mrsa)", df_p_eq[df_p_eq["median_pMIC_mrsa_resistant"].notna()], "median_pMIC_mrsa_resistant"),
]:
    if len(sub) >= 5:
        rho, p_rho = spearmanr(sub["median_pIC50_Ki"], sub[col])
        r, p_r = pearsonr(sub["median_pIC50_Ki"], sub[col])
        print(f"Corr [{label}] (n={len(sub)}): Spearman rho = {rho:.4f} (p={p_rho:.2e}), Pearson r = {r:.4f} (p={p_r:.2e})")

# ==========================================
# PART 2: Live RCSB PDB Query for S. aureus FabI
# ==========================================
print("\n--- Querying RCSB PDB GraphQL for S. aureus FabI structures ---")
pdb_ids = sorted(set([
    "3GR6", "3GNS", "4ALL", "3GNT", "4FS3", "4ALI", "4ALM", "6TBB", "6TBC",
    "4ALK", "4ALN", "4D45", "4D42", "4D43", "4D44", "4D41", "4ALJ", "4NZ9",
    "4BNG", "4BNF", "4BNH", "4BNI", "4BNJ", "4BNK", "4BNL", "4BNM", "4BNN",
    "6YUR", "4CV0", "4CUZ", "9J9A", "4CV1"
]))

gql = """
query($ids: [String!]!) {
  entries(entry_ids: $ids) {
    rcsb_id
    struct { title }
    exptl { method }
    rcsb_entry_info {
      resolution_combined
      experimental_method
    }
    rcsb_accession_info {
      initial_release_date
    }
    nonpolymer_entities {
      nonpolymer_comp {
        chem_comp {
          id
          name
          type
          formula_weight
        }
      }
    }
  }
}
"""
r_gql = SESSION.post("https://data.rcsb.org/graphql", json={"query": gql, "variables": {"ids": pdb_ids}}, timeout=45)
r_gql.raise_for_status()
entries = r_gql.json()["data"]["entries"]

COFACTORS = {"NDP", "NAP", "NAD", "NAI", "NAJ", "NHD", "NADPH", "NADP"}
SOLVENTS = {"HOH", "SO4", "PO4", "CL", "NA", "K", "MG", "CA", "ZN", "GOL", "EDO", "PEG", "DMS", "ACT", "ACE", "MES", "TRS", "FMT", "CIT", "MPD", "BME", "DTT", "IOD", "BR", "NO3", "PGE", "1PE", "PG4", "EPE", "HEPES", "BU1", "SCN", "AZI", "NH4"}

pdb_rows = []
for e in entries:
    pid = e["rcsb_id"]
    title = (e.get("struct") or {}).get("title", "")
    method = (e.get("rcsb_entry_info") or {}).get("experimental_method", "")
    res_list = (e.get("rcsb_entry_info") or {}).get("resolution_combined") or []
    res = round(float(res_list[0]), 2) if res_list else np.nan
    rel_date = ((e.get("rcsb_accession_info") or {}).get("initial_release_date") or "")[:10]
    rel_year = rel_date[:4]
    cofactors = []
    inhibitors = []
    all_ligs = []
    for np_ent in (e.get("nonpolymer_entities") or []):
        cc = ((np_ent.get("nonpolymer_comp") or {}).get("chem_comp") or {})
        cid = cc.get("id", "")
        cname = cc.get("name", "")
        fw = cc.get("formula_weight") or 0
        if not cid:
            continue
        all_ligs.append(f"{cid} ({cname})")
        if cid in COFACTORS:
            cofactors.append(f"{cid} ({cname})")
        elif cid not in SOLVENTS and fw >= 140:
            inhibitors.append(f"{cid} ({cname})")
    pdb_rows.append({
        "pdb_id": pid,
        "resolution_A": res,
        "method": method,
        "release_date": rel_date,
        "release_year": rel_year,
        "has_cofactor": len(cofactors) > 0,
        "cofactors": "; ".join(cofactors),
        "has_inhibitor": len(inhibitors) > 0,
        "inhibitors": "; ".join(inhibitors),
        "title": title,
    })

df_pdb = pd.DataFrame(pdb_rows).sort_values(["has_cofactor", "has_inhibitor", "resolution_A"], ascending=[False, False, True])
df_pdb.to_csv(f"{OUT_DIR}/rcsb_fabi_structures.csv", index=False)
print(f"Saved {len(df_pdb)} RCSB PDB structures to {OUT_DIR}/rcsb_fabi_structures.csv")
print("\nTop 12 holo (cofactor + inhibitor) S. aureus FabI structures by resolution:")
holo = df_pdb[df_pdb["has_cofactor"] & df_pdb["has_inhibitor"]]
print(holo[["pdb_id", "resolution_A", "release_year", "cofactors", "inhibitors"]].head(12).to_string(index=False))
print("\n4CV0 row:")
print(df_pdb[df_pdb["pdb_id"] == "4CV0"][["pdb_id", "resolution_A", "release_year", "cofactors", "inhibitors", "title"]].to_string(index=False))
