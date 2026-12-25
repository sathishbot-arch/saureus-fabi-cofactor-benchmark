import sys, os
sys.path.insert(0, "/workspace/abr-fabi-q1/revision_phase2/scripts")
from docx_helpers import *
import pandas as pd, numpy as np
from docx import Document

B = "/workspace/abr-fabi-q1"
P1 = B + "/revision_phase1/results"
PKG = B + "/revision_phase1/pkg/ABR_FabI_JCIM_Data_Package"
OUT = B + "/jcim_submission/ABR_FabI_JCIM_Supporting_Information.docx"

cb = pd.read_csv(f"{P1}/cluster_bootstrap_all_models.csv")
pc = pd.read_csv(f"{P1}/paired_cluster_bootstrap_comparisons.csv")
bed = pd.read_csv(f"{P1}/bedroc_prevalence_null.csv")
sens = pd.read_csv(f"{P1}/sensitivity_scenarios_comparisons.csv")
sensm = pd.read_csv(f"{P1}/sensitivity_scenarios_metrics.csv")
lodo = pd.read_csv(f"{P1}/lodo_metrics.csv")
lodoc = pd.read_csv(f"{P1}/lodo_comparisons.csv")
enz = pd.read_csv(f"{P1}/enzyme_informed_scaffold_cv.csv")
rd = pd.read_csv(f"{P1}/redocking_rank_breakdown.csv")
l2v = pd.read_csv(f"{P1}/l2v_construct_audit.csv")
s1 = pd.read_csv(f"{PKG}/tables_jcim/TableS1_receptor_audit_clean.csv")
t4 = pd.read_csv(f"{PKG}/tables_jcim/Table4_external_clean.csv")
aud = pd.read_csv(f"{P1}/endpoint_audit.csv")
exh_path = B + "/revision_phase1/exhaustiveness_summary.csv"
exh = pd.read_csv(exh_path) if os.path.exists(exh_path) else None

def sg(x):
    if pd.isna(x): return "—"
    return f3(float(x), True)
def lab_pred(p):
    return (str(p).replace("baseline_", "").replace("_", " ")
            .replace("raw 4CV0", "raw R+ 4CV0 score").replace("raw 4ALI", "raw R+ 4ALI score")
            .replace("harmonic consensus", "unfitted harmonic-rank consensus")
            .replace("boltzmann consensus", "Boltzmann consensus").replace("pEnz", "pEnz"))
def tgt(t):
    return "pMIC" if t == "pMIC" else "ΔpActivity"

doc = Document()
setup(doc, landscape=True, margin=0.7)
footer_page_numbers(doc, "JCIM Supporting Information — S. K. Kamaraj")
para(doc, "Supporting Information", align="center", bold=True, size=16, space_after=4)
para(doc, "Cofactor Retention in //Staphylococcus aureus// FabI Docking and Scaffold-Split Benchmarking of Whole-Cell pMIC and ΔpActivity", align="center", bold=True, size=13, space_after=6)
para(doc, "Sathish Kumar Kamaraj", align="center", size=12, space_after=1)
para(doc, "Professor Titular C (Senior grade)", align="center", size=11, space_after=0)
para(doc, "Centro de Investigación en Ciencia Aplicada y Tecnología Avanzada (CICATA), Unidad Altamira, Instituto Politécnico Nacional (IPN), Km 14.5 Carretera Tampico–Puerto Industrial Altamira, Altamira, Tamaulipas 89600, Mexico", align="center", size=10, space_after=2)
para(doc, "E-mail: skamaraj@ipn.mx; ORCID: 0000-0001-5145-6962", align="center", size=10, space_after=8)
para(doc, "Receptor states are labeled cofactor-removed (R−) and cofactor-retained (R+). All values were computed from the audited receptors and the Phase 1 revision scripts in revision_phase1/results.", size=10)

heading(doc, "Table S1. Receptor-preparation audit", 1)
caption(doc, "Table S1.", "Atom counts in the cleaned receptor PDBQT files. R− receptors contain no cofactor and no UNL atoms. R+ receptors contain one NADP⁺/NADPH copy (48 heavy atoms + 7 polar hydrogens = 55 PDBQT atoms) and no UNL atoms.")
hdr = ["PDB", "Res. (Å)", "Cofactor", "Ligand", "R− total", "R− cofactor", "R− UNL", "R+ total", "R+ cofactor", "R+ heavy", "R+ polar H", "R+ UNL"]
rows = [[r.PDB, f"{r.Resolution_A:.2f}", r.Cofactor, r.Native_ligand, r.Apo_total_atoms, r.Apo_cofactor_atoms, r.Apo_UNL_atoms, r.Holo_total_atoms, r.Holo_cofactor_atoms, r.Holo_cofactor_heavy, r.Holo_cofactor_polar_H, r.Holo_UNL_atoms] for _, r in s1.iterrows()]
table(doc, hdr, rows, size=8)

heading(doc, "Table S2. All scaffold-split models and fair baselines", 1)
caption(doc, "Table S2.", "Out-of-fold metrics for all 40 scaffold-split models (4 feature sets × 5 estimators × 2 targets) and unfitted or enzyme-informed baselines. Confidence intervals are scaffold-cluster bootstrap intervals from 5,000 resamples of 53 scaffolds.")
hdr = ["Target", "Predictor", "n", "ρ", "Cluster 95% CI", "R²", "RMSE", "MAE", "ROC-AUC", "BEDROC₂₀"]
rows = []
for _, r in cb.iterrows():
    baseline_rank = str(r.predictor).startswith("baseline") and r.predictor != "baseline_pEnz"
    rows.append([tgt(r.target), lab_pred(r.predictor), int(r.n), sg(r.rho), f"[{sg(r.scaffold_ci_lo)}, {sg(r.scaffold_ci_hi)}]", "—" if baseline_rank else sg(r.R2), "—" if baseline_rank else f"{r.RMSE:.3f}", "—" if baseline_rank else f"{r.MAE:.3f}", f"{r.AUC:.3f}", f"{r.BEDROC20:.3f}"])
table(doc, hdr, rows, size=7.5)
para(doc, "R² and RMSE are omitted for unfitted docking scores and rank consensuses because those scores are not calibrated predictions.", size=9)

heading(doc, "Table S3. Paired scaffold-cluster bootstrap comparisons", 1)
caption(doc, "Table S3.", "Paired Δρ from 5,000 scaffold-cluster bootstrap resamples. Intervals are conditional on the stored out-of-fold predictions and do not include refitting uncertainty.")
hdr = ["Comparison", "Target", "ρ baseline", "ρ model", "Δρ", "95% CI", "p"]
pc_show = pc[~pc.comparison.str.contains("RandomForest") | ~pc.comparison.str.contains("A \(RandomForest\)")]
# exclude the mixed-estimator contrast of D ExtraTrees against fitted Model A RandomForest
pc_show = pc[~pc.comparison.str.contains(r"vs A \(RandomForest\)")]
rows = [[r.comparison, tgt(r.target), sg(r.rho_baseline), sg(r.rho_model), sg(r.delta_rho), f"[{sg(r.ci_lo)}, {sg(r.ci_hi)}]", f"{r.p:.3f}"] for _, r in pc_show.iterrows()]
print("paired rows kept", len(pc_show), "of", len(pc))
table(doc, hdr, rows, size=7.5)

heading(doc, "Table S4. Enzyme-potency-informed correction", 1)
caption(doc, "Table S4.", "Scaffold-split prediction of pMIC using measured pEnz alone, pEnz plus a training-fold shift, and direct Ridge models that include pEnz.")
hdr = ["Predictor", "ρ", "Cluster 95% CI", "R²", "RMSE", "MAE", "ROC-AUC"]
rows = [[r.predictor, sg(r.rho), f"[{sg(r.scaffold_ci_lo)}, {sg(r.scaffold_ci_hi)}]", sg(r.R2), f"{r.RMSE:.3f}", f"{r.MAE:.3f}", f"{r.AUC:.3f}"] for _, r in enz.iterrows()]
table(doc, hdr, rows, size=8)

heading(doc, "Table S5. Prevalence-matched BEDROC₂₀ nulls", 1)
caption(doc, "Table S5.", "BEDROC₂₀ compared with 20,000 prevalence-matched random rankings. pMIC uses 94/134 actives (MIC ≤ 8 µg/mL). ΔpActivity uses 103/134 compounds with ΔpActivity ≥ −1.5.")
hdr = ["Target", "Predictor", "Positives", "n", "BEDROC₂₀", "Null mean", "Null 95% interval", "Empirical p"]
rows = [[tgt(r.target), lab_pred(r.predictor), int(r.positives), int(r.n), f"{r.BEDROC20:.3f}", f"{r.null_mean:.3f}", f"[{r.null_lo:.3f}, {r.null_hi:.3f}]", f"{r.empirical_p:.4f}"] for _, r in bed.iterrows()]
table(doc, hdr, rows, size=7.5)

heading(doc, "Table S6. Endpoint, record, and mass sensitivity", 1)
caption(doc, "Table S6.", "Refitted scaffold-split comparisons under alternate endpoint definitions and exclusions. S0 uses the archived out-of-fold predictions; S1 refits the original endpoints.")
hdr = ["Scenario", "n", "Comparison", "Δρ", "95% CI", "p"]
rows = [[r.scenario, int(r.n), r.comparison, sg(r.delta_rho), f"[{sg(r.ci_lo)}, {sg(r.ci_hi)}]", f"{r.p:.3f}"] for _, r in sens.iterrows()]
table(doc, hdr, rows, size=7)
caption(doc, "Table S6b.", "Scenario-level out-of-fold Spearman ρ.")
hdr = ["Scenario", "n", "Scaffolds", "Target", "Model", "Estimator", "ρ", "Cluster 95% CI", "R²"]
rows = [[r.scenario, int(r.n), int(r.n_scaffolds), tgt(r.target), r.model, r.estimator, sg(r.rho), f"[{sg(r.ci_lo)}, {sg(r.ci_hi)}]", "—" if pd.isna(r.R2) else sg(r.R2)] for _, r in sensm.iterrows()]
table(doc, hdr, rows, size=6.5)

heading(doc, "Table S7. Endpoint audit", 1)
n_ic50 = int((aud.enzyme_types == "IC50").sum()); n_both = int((aud.enzyme_types == "IC50+Ki").sum()); n_ki = int((aud.enzyme_types == "Ki").sum())
diff = (aud.pMIC_log_median - aud.pMIC_archived).abs()
para(doc, f"Enzyme-record classes among the 134 exact-MIC compounds: {n_ic50} IC₅₀-only, {n_both} IC₅₀+Kᵢ, and {n_ki} Kᵢ-only. The archived pMIC equals the logarithm of the median mass-derived molar MIC. The median of the logarithms differed from the archived pMIC by more than 0.0001 for {int((diff > 1e-4).sum())} compounds; the maximum absolute difference was {diff.max():.3f}.", size=10)
caption(doc, "Table S7.", "Per-compound enzyme-record class, pEnz, IC₅₀-only potency, and pMIC definitions.")
hdr = ["Compound", "Enzyme records", "pEnz", "IC₅₀-only", "pMIC archived", "pMIC median of logs", "Unflagged pMIC", "MW"]
rows = []
for _, r in aud.iterrows():
    rows.append([r.molecule_chembl_id, r.enzyme_types, f"{r.pEnz:.3f}", "—" if pd.isna(r.pIC50_only) else f"{r.pIC50_only:.3f}", f"{r.pMIC_archived:.3f}", f"{r.pMIC_log_median:.3f}", "—" if pd.isna(r.pMIC_unflagged_log_median) else f"{r.pMIC_unflagged_log_median:.3f}", f"{r.mw:.2f}"])
table(doc, hdr, rows, size=6.5)

heading(doc, "Table S8. Leave-one-document-out cross-validation", 1)
caption(doc, "Table S8.", "Leave-one-document-out prediction of pMIC for 110 compounds that each come from a single ChEMBL document (10 documents).")
hdr = ["Model", "n", "ρ", "R²", "RMSE", "MAE"]
rows = [[r.model, int(r.n), sg(r.rho), sg(r.R2), f"{r.RMSE:.3f}", f"{r.MAE:.3f}"] for _, r in lodo.iterrows()]
table(doc, hdr, rows, size=8)
caption(doc, "Table S8b.", "Document-cluster bootstrap comparisons.")
hdr = ["Baseline", "Model", "Δρ", "95% CI", "p", "ΔMAE"]
rows = [[r.baseline, r.model, sg(r.delta_rho), f"[{sg(r.ci_lo)}, {sg(r.ci_hi)}]", f"{r.p:.3f}", sg(r.delta_MAE)] for _, r in lodoc.iterrows()]
table(doc, hdr, rows, size=8)

heading(doc, "Table S9. Redocking rank breakdown", 1)
caption(doc, "Table S9.", "Native-ligand redocking. Requested poses = 9. The first rank below 2.0 Å separates sampling from ranking.")
hdr = ["PDB", "Cofactor", "Ligand", "State", "Poses returned", "Top-1 RMSD (Å)", "Best RMSD (Å)", "First rank < 2 Å", "Top-1 pass", "Any pose pass"]
rows = []
for _, r in rd.iterrows():
    st = "R−" if r.state == "Rminus" else "R+"
    fr = "—" if pd.isna(r.first_rank_below_2A) else str(int(r.first_rank_below_2A))
    rows.append([r.pdb, r.cofactor, r.native_ligand, st, int(r.poses_returned), f"{r.top1_rmsd:.3f}", f"{r.best_rmsd:.3f}", fr, bool(r.top1_pass), bool(r.any_pose_pass)])
table(doc, hdr, rows, size=7.5)

heading(doc, "Table S10. L2V construct annotation and pose-count audit", 1)
caption(doc, "Table S10.", "SEQADV annotation of an engineered Leu2Val substitution. The annotation is present for 4D44, 4ALK, 4CV1, 4ALI, and 4CV0 and absent for 6YUR.")
hdr = ["PDB", "Engineered L2V annotated", "Chain A residue 2"]
rows = [[r.pdb, bool(r.L2V), "unresolved" if pd.isna(r.residue_2_chainA) else r.residue_2_chainA] for _, r in l2v.iterrows()]
table(doc, hdr, rows, size=8)
para(doc, "Screening requested n_poses = 3. All 1,134 saved screening pose files per receptor state contain one MODEL, so the number of poses returned during screening cannot be recovered from the saved files. Ligands above 700 Da were docked with max_evals capped at 40,000. Redocking requested 9 poses; R+ 4D44 returned 7 and R+ 4ALK returned 8.", size=10)

heading(doc, "Table S11. Exhaustiveness sensitivity", 1)
if exh is None:
    para(doc, "EXHAUSTIVENESS_PENDING", size=10)
else:
    caption(doc, "Table S11.", "Stratified subset of 24 compounds docked with seed 42 at exhaustiveness 4, 8, and 16. Spearman ρ and median top-1 Vina score shift are relative to exhaustiveness 4.")
    hdr = ["Receptor", "State", "Exhaustiveness", "n", "Spearman ρ vs ex. 4", "Median shift", "Mean shift", "Median |shift|", "Max |shift|", "Improved by > 0.5"]
    rows = [[r.receptor, str(r.state).replace("R-", "R−"), int(r.exhaustiveness), int(r.n), f"{r.spearman_rho:.3f}", f"{r.median_shift:+.3f}", f"{r.mean_shift:+.3f}", f"{r.median_abs_shift:.3f}", f"{r.max_abs_shift:.3f}", int(r.n_improved_by_gt_0_5) if hasattr(r, "n_improved_by_gt_0_5") else int(r["n_improved_by_gt_0.5"])] for _, r in exh.iterrows()]
    table(doc, hdr, rows, size=7.5)

heading(doc, "Table S12. External compounds", 1)
caption(doc, "Table S12.", "External compounds from Marbán-González et al. Chloramphenicol ATCC 29213 pMIC is 4.66 (MIC 7.0 µg/mL) in Table 1 of the source paper.")
hdr = ["ID", "Compound", "MW", "RDKit MolLogP", "Tmax", "ATCC MIC (µg/mL)", "ATCC pMIC", "R− Boltzmann rank", "R+ Boltzmann rank", "R+ mean rank", "Positive R+ scores"]
rows = [[r.ID, r.Compound, f"{r.MW:.1f}", f"{r.cLogP:.2f}", f"{r.Tmax_134:.3f}", f"{r.ATCC_MIC:.1f}", f"{r.ATCC_pMIC:.2f}", int(r.Apo_rank_Boltz), int(r.Holo_rank_Boltz), int(r.Holo_rank_Mean), int(r.Clashes)] for _, r in t4.iterrows()]
table(doc, hdr, rows, size=7.5)

heading(doc, "Table S13. JCIM reproducibility checklist", 1)
checks = [
 ["Data source", "ChEMBL target CHEMBL3994; local extracts dated 23 December 2026. The original download logs do not record a ChEMBL release identifier."],
 ["Structures", "RCSB PDB 4D44, 4ALK, 4CV1, 6YUR, 4ALI, 4CV0. Receptor states are cofactor-removed (R−) and cofactor-retained (R+)."],
 ["Docking software", "AutoDock Vina 1.2.7; seed 42; screening exhaustiveness 4; redocking exhaustiveness 16."],
 ["Splits", "Five-fold Bemis–Murcko GroupKFold; 53 scaffolds; fold sizes 27, 27, 27, 27, 26. Inner RidgeCV/ElasticNetCV folds were not scaffold-grouped."],
 ["Uncertainty", "5,000 scaffold-cluster bootstrap resamples, conditional on stored out-of-fold predictions."],
 ["Enrichment", "BEDROC₂₀ compared with a prevalence-matched Monte Carlo null."],
 ["Code and files", "Phase 1 scripts and outputs are included in the data package. [GitHub repository URL and Zenodo archival DOI to be inserted upon final release]"],
 ["External test", "Five external compounds are out-of-domain extrapolation examples, not a prospective validation set."],
]
table(doc, ["Item", "Record"], checks, size=8)
doc.save(OUT)
print("si saved", OUT, "exh", exh is not None)
