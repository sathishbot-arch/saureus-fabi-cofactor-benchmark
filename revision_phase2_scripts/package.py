import os, shutil, zipfile, glob
import pandas as pd

B = "/workspace/abr-fabi-q1"
SRC = B + "/revision_phase1/pkg/ABR_FabI_JCIM_Data_Package"
J = B + "/jcim_submission"
STAGE_ROOT = B + "/revision_phase2/pkg"
STAGE = STAGE_ROOT + "/ABR_FabI_JCIM_Data_Package"
shutil.rmtree(STAGE_ROOT, ignore_errors=True)
os.makedirs(STAGE)

def copytree(src, dst):
    shutil.copytree(src, os.path.join(STAGE, dst))

copytree(SRC + "/receptors/truly_apo", "receptors/cofactor_removed_Rminus")
copytree(SRC + "/receptors/single_cofactor_true_holo", "receptors/cofactor_retained_Rplus")
copytree(SRC + "/ligands", "ligands")
copytree(SRC + "/poses/truly_apo", "poses/cofactor_removed_Rminus")
copytree(SRC + "/poses/single_cofactor_true_holo", "poses/cofactor_retained_Rplus")
copytree(SRC + "/gate1/truly_apo", "gate1/cofactor_removed_Rminus")
copytree(SRC + "/gate1/single_cofactor_true_holo", "gate1/cofactor_retained_Rplus")
copytree(SRC + "/gate2", "gate2")
copytree(SRC + "/data", "data")

# original analysis scripts, excluding superseded JCIM build scripts
os.makedirs(STAGE + "/scripts/original_analysis")
for f in os.listdir(SRC + "/scripts"):
    p = os.path.join(SRC + "/scripts", f)
    if os.path.isfile(p):
        shutil.copy2(p, os.path.join(STAGE, "scripts/original_analysis", f))

os.makedirs(STAGE + "/revision_phase1/results")
for f in os.listdir(B + "/revision_phase1"):
    p = os.path.join(B + "/revision_phase1", f)
    if os.path.isfile(p) and f.endswith((".py", ".csv", ".log", ".txt")) and f != "current_ms_numbered.txt":
        shutil.copy2(p, os.path.join(STAGE, "revision_phase1", f))
for f in os.listdir(B + "/revision_phase1/results"):
    shutil.copy2(os.path.join(B + "/revision_phase1/results", f), os.path.join(STAGE, "revision_phase1/results", f))

os.makedirs(STAGE + "/revision_phase2_scripts")
for f in os.listdir(B + "/revision_phase2/scripts"):
    if f.endswith(".py"):
        shutil.copy2(os.path.join(B + "/revision_phase2/scripts", f), os.path.join(STAGE, "revision_phase2_scripts", f))

copytree(J + "/figures_jcim", "figures_jcim")
shutil.copy2(J + "/ABR_FabI_JCIM_Graphical_Abstract_Canva.png", STAGE + "/figures_jcim/ABR_FabI_JCIM_Graphical_Abstract_Canva.png")
shutil.copy2(J + "/ABR_FabI_JCIM_Graphical_Abstract_Canva.pdf", STAGE + "/figures_jcim/ABR_FabI_JCIM_Graphical_Abstract_Canva.pdf")

# revised tables: rename historical Apo/Holo column labels
os.makedirs(STAGE + "/tables_jcim")
os.makedirs(J + "/tables_jcim", exist_ok=True)
for f in os.listdir(J + "/tables_jcim"):
    os.remove(os.path.join(J + "/tables_jcim", f))

def relabel(df):
    df = df.copy()
    df.columns = [c.replace("Apo_", "Rminus_").replace("Holo_", "Rplus_").replace("apo_", "Rminus_").replace("holo_", "Rplus_").replace("cLogP", "MolLogP").replace("charge_pH74", "rule_based_ionization_proxy") for c in df.columns]
    for c in df.columns:
        if df[c].dtype == object:
            df[c] = df[c].astype(str).str.replace("Model_B_Holo_Ensemble", "Model_B_Rplus_Ensemble", regex=False)
    return df

for f in ["Table1_redocking_clean.csv", "Table2_gate1_clean.csv", "Table4_external_clean.csv", "TableS1_receptor_audit_clean.csv"]:
    df = relabel(pd.read_csv(os.path.join(SRC, "tables_jcim", f)))
    name = f.replace("_clean", "_revised")
    df.to_csv(os.path.join(STAGE, "tables_jcim", name), index=False)
    df.to_csv(os.path.join(J, "tables_jcim", name), index=False)

# phase 1 tables
for f in ["cluster_bootstrap_all_models.csv", "paired_cluster_bootstrap_comparisons.csv", "bedroc_prevalence_null.csv", "sensitivity_scenarios_comparisons.csv", "sensitivity_scenarios_metrics.csv", "lodo_metrics.csv", "lodo_comparisons.csv", "enzyme_informed_scaffold_cv.csv", "redocking_rank_breakdown.csv", "l2v_construct_audit.csv", "endpoint_audit.csv"]:
    shutil.copy2(os.path.join(B + "/revision_phase1/results", f), os.path.join(STAGE, "tables_jcim", f))
    shutil.copy2(os.path.join(B + "/revision_phase1/results", f), os.path.join(J, "tables_jcim", f))
for f in ["exhaustiveness_summary.csv", "exhaustiveness_by_stratum.csv", "exhaustiveness_runs.csv"]:
    shutil.copy2(os.path.join(B + "/revision_phase1", f), os.path.join(STAGE, "tables_jcim", f))
    shutil.copy2(os.path.join(B + "/revision_phase1", f), os.path.join(J, "tables_jcim", f))

# drop the mixed-estimator headline row from the paired comparison copy
pc = pd.read_csv(os.path.join(STAGE, "tables_jcim", "paired_cluster_bootstrap_comparisons.csv"))
pc = pc[~pc.comparison.str.contains(r"vs A \(RandomForest\)")]
pc.to_csv(os.path.join(STAGE, "tables_jcim", "paired_cluster_bootstrap_comparisons.csv"), index=False)
pc.to_csv(os.path.join(J, "tables_jcim", "paired_cluster_bootstrap_comparisons.csv"), index=False)

readme = """ABR_FabI_JCIM_Data_Package
===========================
Revised JCIM package (24 December 2026).

receptors/cofactor_removed_Rminus/     Cofactor-removed (R-) receptor files (0 cofactor atoms, 0 UNL atoms). Some historical file names still end in _receptor_holo.
receptors/cofactor_retained_Rplus/     Cofactor-retained (R+) receptor files (55 cofactor atoms = 48 heavy + 7 polar H, 0 UNL atoms).
ligands/                               Prepared ligand files.
poses/                                 Docking poses for both receptor states.
gate1/, gate2/                         Docking and scaffold-split outputs from the cleaned single-cofactor run.
data/                                  ChEMBL target CHEMBL3994 benchmark, RCSB metadata, external ACS Omega (2026) compounds, references.
revision_phase1/                       Phase 1 revision scripts and outputs: scaffold-cluster bootstrap, BEDROC nulls, sensitivity, LODO, forensic checks, exhaustiveness runs.
revision_phase2_scripts/               Scripts that rebuilt the revised figures and documents.
figures_jcim/                          Revised Figures 1-5, matplotlib TOC graphic, and Canva graphical abstract.
tables_jcim/                           Revised tables. Historical Apo/Holo column names were relabeled Rminus/Rplus.

Software: AutoDock Vina 1.2.7, Meeko 0.9.0, RDKit 2026.09.3, Python 3.12; random seed 42.
[GitHub repository URL and Zenodo archival DOI to be inserted upon final release]
"""
open(os.path.join(STAGE, "README.txt"), "w").write(readme)

zp = J + "/ABR_FabI_JCIM_Data_Package.zip"
if os.path.exists(zp):
    os.remove(zp)
n = 0
with zipfile.ZipFile(zp, "w", zipfile.ZIP_DEFLATED) as z:
    for root, _, files in os.walk(STAGE):
        for f in files:
            s = os.path.join(root, f)
            z.write(s, os.path.relpath(s, STAGE_ROOT))
            n += 1
print("files", n, "zip bytes", os.path.getsize(zp))
