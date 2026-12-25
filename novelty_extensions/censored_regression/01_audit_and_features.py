"""Extension #2 step 1: audit the 50 compounds without an exact MIC and build the 184-compound feature table."""
import json
import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors, rdMolDescriptors, QED
from rdkit.Chem.Scaffolds import MurckoScaffold

B = "/workspace/abr-fabi-q1"
OUT = f"{B}/novelty_extensions/censored_regression"
src = open(f"{B}/gate2_abr_modeling.py").read()
start = src.index("# SMARTS for pH 7.4")
end = src.index('print("Computing RDKit 2D + 3D ETKDGv3 ABR descriptors')
ns = dict(Chem=Chem, AllChem=AllChem, Descriptors=Descriptors, rdMolDescriptors=rdMolDescriptors, QED=QED, MurckoScaffold=MurckoScaffold)
exec(src[start:end], ns)
desc = ns["compute_abr_descriptors"]

paired = pd.read_csv(f"{B}/chembl_fabi_paired_ic50_mic.csv")
mic = pd.read_csv(f"{B}/chembl_sa_mic_records_paired.csv")
holo = pd.read_csv(f"{B}/gate1_docking/outputs_holo/gate1_holo_ensemble_scores.csv")
f134 = pd.read_csv(f"{B}/gate2_abr/gate2_chembl134_abr_features.csv")

FEAT_C = ["MW", "cLogP", "TPSA", "HBD", "HBA", "RotBonds", "Fsp3", "QED", "BertzCT", "LabuteASA",
          "NPR1", "NPR2", "Globularity", "PBF", "RotBondFrac", "AromaticRings", "est_charge_pH74",
          "is_acidic", "is_basic", "is_zwitterionic", "is_neutral", "cLogP_over_TPSA", "amphiphilic_proxy"]
DOCK = ["vina_4D44", "vina_4ALK", "vina_4CV1", "vina_6YUR", "vina_4ALI", "vina_4CV0",
        "ensemble_boltzmann_kcal_mol", "ensemble_mean_kcal_mol", "cofactor_pref_nadp_minus_nadph",
        "best_pose_d_tyr157_OH_A", "best_pose_d_cofactor_A", "best_pose_d_nicotinamide_A", "n_pdbs_steric_clash_dg_gt0",
        "ensemble_harmonic_rank"]

d = paired.copy()
h = holo.set_index("ligand_id")
for c in DOCK:
    d[c] = d.molecule_chembl_id.map(h[c])
dd = pd.DataFrame([desc(s, c) for s, c in zip(d.canonical_smiles, d.molecule_chembl_id)])
d = pd.concat([d.reset_index(drop=True), dd], axis=1)

# verify descriptors reproduce the archived 134 table
chk = d[d.has_exact_mic].set_index("molecule_chembl_id")
ref = f134.set_index("molecule_chembl_id")
maxdiff = {c: float(np.nanmax(np.abs(chk.loc[ref.index, c].astype(float) - ref[c].astype(float)))) for c in FEAT_C}
print("descriptor reproduction max abs diff:", max(maxdiff.values()), {k: v for k, v in maxdiff.items() if v > 1e-6})

# ---------- censoring audit ----------
mic["rel"] = mic.standard_relation.astype(str).str.strip().replace({"nan": "none"})
rows = []
for _, r in d.iterrows():
    cid = r.molecule_chembl_id
    rec = mic[mic.molecule_chembl_id == cid]
    ex = rec[rec.rel == "="]
    gt = rec[rec.rel == ">"]
    le = rec[rec.rel == "<="]
    nn = rec[rec.rel == "none"]
    row = dict(molecule_chembl_id=cid, has_exact_mic=bool(r.has_exact_mic), mw=r.mw,
               n_records=len(rec), n_exact=len(ex), n_gt=len(gt), n_le=len(le), n_no_value=len(nn),
               gt_thresholds_ug_mL=";".join(f"{x:g}" for x in sorted(set(gt.mic_ug_mL.dropna()))),
               le_thresholds_ug_mL=";".join(f"{x:g}" for x in sorted(set(le.mic_ug_mL.dropna()))),
               documents=";".join(sorted(set(rec.document_chembl_id.astype(str)))))
    if r.has_exact_mic:
        row["censor_type"] = "exact"
        pmic = -np.log10((r.median_MIC_ug_mL_all / r.mw) * 1e-3)
        row["pMIC_obs"] = pmic
        row["bound_ug_mL"] = r.median_MIC_ug_mL_all
    elif len(gt) > 0 and len(le) == 0:
        # MIC > X  => pMIC < pMIC(X); most informative (largest) threshold
        X = float(gt.mic_ug_mL.max())
        row["censor_type"] = "right_censored_MIC (MIC > X; pMIC left-censored)"
        row["bound_ug_mL"] = X
        row["pMIC_obs"] = -np.log10((X / r.mw) * 1e-3)
    elif len(le) > 0 and len(gt) == 0:
        # MIC <= X => pMIC >= pMIC(X); most informative (smallest) threshold
        X = float(le.mic_ug_mL.min())
        row["censor_type"] = "left_censored_MIC (MIC <= X; pMIC right-censored)"
        row["bound_ug_mL"] = X
        row["pMIC_obs"] = -np.log10((X / r.mw) * 1e-3)
    else:
        row["censor_type"] = "ambiguous"
    rows.append(row)
aud = pd.DataFrame(rows)
aud["scaffold"] = d.bemis_murcko_scaffold.values
aud.to_csv(f"{OUT}/censored_records_audit_184.csv", index=False)
d = d.merge(aud[["molecule_chembl_id", "censor_type", "bound_ug_mL", "pMIC_obs"]], on="molecule_chembl_id")
d["pEnz"] = d.median_pIC50_Ki
d.to_csv(f"{OUT}/features_184_with_censoring.csv", index=False)

# compare archived pMIC for exact
ref_p = f134.set_index("molecule_chembl_id").pMIC
ex_p = d[d.has_exact_mic].set_index("molecule_chembl_id").pMIC_obs
print("exact pMIC max diff vs archived:", float((ex_p.loc[ref_p.index] - ref_p).abs().max()))

summary = dict(
    n_total=int(len(aud)),
    censor_type_counts=aud.censor_type.value_counts().to_dict(),
    right_censored_MIC_threshold_counts=aud[aud.censor_type.str.startswith("right")]["bound_ug_mL"].value_counts().sort_index().to_dict(),
    left_censored_MIC_threshold_counts=aud[aud.censor_type.str.startswith("left")]["bound_ug_mL"].value_counts().sort_index().to_dict(),
    record_relation_counts_all=mic.rel.value_counts().to_dict(),
    scaffolds_134=int(aud[aud.has_exact_mic].scaffold.nunique()),
    scaffolds_184=int(aud.scaffold.nunique()),
    scaffolds_added=int(aud.scaffold.nunique() - aud[aud.has_exact_mic].scaffold.nunique()),
    censored_compounds_on_new_scaffolds=int((~aud.loc[~aud.has_exact_mic, "scaffold"].isin(set(aud.loc[aud.has_exact_mic, "scaffold"]))).sum()),
    pEnz_missing_184=int(d.pEnz.isna().sum()),
)
json.dump(summary, open(f"{OUT}/censored_audit_summary.json", "w"), indent=1, default=str)
print(json.dumps(summary, indent=1, default=str))
print(aud[~aud.has_exact_mic].groupby(["censor_type", "bound_ug_mL", "documents"]).size().to_string())
