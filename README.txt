ABR_FabI_JCIM_Data_Package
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
figures_jcim/                          Revised Figures 1-6, matplotlib TOC graphic, and Canva graphical abstract.
tables_jcim/                           Revised tables. Historical Apo/Holo column names were relabeled Rminus/Rplus.

Software: AutoDock Vina 1.2.7, Meeko 0.9.0, RDKit 2026.09.3, Python 3.12; random seed 42.
[GitHub repository URL and Zenodo archival DOI to be inserted upon final release]

novelty_extensions/redox_swap/          Extension 1: opposite-redox cofactor swap (NAP <-> NDP) on identical R+ backbones; Vina map comparison, redocking, 1,134-pose screen, paired comparisons.
novelty_extensions/receptors_redox_swap/ Extension 1: redox-swapped R+ receptor files and receptor audit.
novelty_extensions/censored_regression/ Extension 2: censoring-aware modeling of all 184 paired compounds. Use censored_cv_metrics_verified.csv and censored_paired_comparisons_verified.csv (higher C-index = better concordance). censored_cv_metrics.csv is identical to the verified file; 02_censored_modeling.py has the concordance sign corrected.
novelty_extensions/cofactor_detector/   Extension 3: DeltaScore_cof = Score(R+) - Score(R-) detector performance, per-PDB summary, external compounds, and CLI run outputs.
cofactor_audit_cli/                     Extension 3: open-source MIT-licensed cofactor-audit command-line tool (receptor, poses, delta-score) with unit tests.
integration_v3_scripts/                 Scripts that added the three extensions to the manuscript, Supporting Information, cover letter, Figure 6, and this package.
