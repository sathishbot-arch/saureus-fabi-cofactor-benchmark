import sys, os
sys.path.insert(0, "/workspace/abr-fabi-q1/revision_phase2/scripts")
sys.path.insert(0, "/workspace/abr-fabi-q1/integration_v3/scripts")
from ext_common import *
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

def yn(v): return "yes" if bool(v) else "no"
def num(x, nd=3, sign=False):
    if pd.isna(x): return "—"
    return f3(float(x), sign) if nd == 3 else f2(float(x), sign)

# ---------------- Extension 1 ----------------
heading(doc, "Table S14. Opposite-redox cofactor swap: affinity maps, redocking, and receptor audit", 1)
caption(doc, "Table S14.", "Extension 1. NAP ↔ NDP swap on identical R+ protein backbones. Each receptor has 20 AutoDock Vina 1.2 affinity maps.")
rows = []
mp = D["maps"]; rd_ = D["redock"]; ra = D["raudit"].set_index("pdb_id")
for pdb in ["4D44", "4ALK", "4CV1", "6YUR", "4ALI", "4CV0"]:
    m = mp[mp.pdb_id == pdb]
    nat = rd_[(rd_.pdb_id == pdb) & (rd_.receptor_state == "R+_native")].iloc[0]
    sw = rd_[(rd_.pdb_id == pdb) & (rd_.receptor_state == "R+_swap")].iloc[0]
    a = ra.loc[pdb]
    rows.append([pdb, f"{m.native_cofactor.iloc[0]} → {m.swapped_cofactor.iloc[0]}", str(len(m)), f"{int(m.n_grid_values.iloc[0]):,}",
                 yn(m.identical_sha256.all()), f"{m.max_abs_diff.max():.1f}", str(int(m.n_grid_points_differ.sum())),
                 yn(a.protein_lines_identical), f"{a.max_heavy_coord_dev_swap_vs_native_A:.1f}",
                 f"{f3(nat.top1_vina_score)} / {f3(sw.top1_vina_score)}", f"{nat.top1_rmsd_A:.3f} / {sw.top1_rmsd_A:.3f}"])
table(doc, ["PDB", "Cofactor swap", "Maps", "Grid points per map", "All maps identical (SHA-256)", "Max |Δ|", "Differing grid points", "Protein records identical", "Max cofactor coordinate deviation (Å)", "Top-1 Vina score native / swap", "Top-1 RMSD (Å) native / swap"], rows, size=7)

heading(doc, "Table S15. Opposite-redox cofactor swap: paired score comparisons and scaffold-cluster bootstrap ρ", 1)
caption(doc, "Table S15a.", "Paired comparisons of native and swapped R+ Vina scores, and the confounded comparison of native NDP and native NAP structures.")
rows = []
for _, r in D["pw"].iterrows():
    rows.append([r.comparison, str(int(r.n)), f3(r.mean_native), f3(r.mean_swap), f"{r.spearman_native_vs_swap:.4f}",
                 "—" if pd.isna(r.statistic) else f"{r.statistic:.1f}", "—" if pd.isna(r.p) else fpv(r.p),
                 str(int(r.n_nonzero)), f3(r.median_diff), f"{r.max_abs_diff:.3f}"])
table(doc, ["Comparison", "n", "Mean native", "Mean swap", "Spearman ρ", "Wilcoxon statistic", "p", "Nonzero differences", "Median difference", "Max |difference|"], rows, size=6.5)
para(doc, "In the context row, the columns labeled mean native and mean swap hold the per-ligand mean scores of the native NAP structures (4D44, 4ALK, 6YUR, 4ALI) and the native NDP structures (4CV1, 4CV0), respectively. Wilcoxon tests are undefined when all paired differences are zero.", size=8)
caption(doc, "Table S15b.", "Scaffold-cluster bootstrap Spearman ρ (n = 134 exact-MIC compounds) for native and swapped R+ scores.")
rows = []
for _, r in D["rho1"].iterrows():
    rows.append([r.receptor, r.target, str(int(r.n)), f3(r.rho_native, True), f3(r.rho_swap, True), f3(r.delta_rho_swap_minus_native, True), fpv(r.p_delta), yn(r.identical_predictions)])
table(doc, ["Receptor", "Target", "n", "ρ native", "ρ swap", "Δρ swap − native", "p", "Identical predictions"], rows, size=7)
caption(doc, "Table S15c.", "External compounds: native versus swapped R+ Vina scores (kcal/mol).")
rows = [[r.ligand_id, r.pdb_id, r.native_cofactor, f3(r.score_native), f3(r.score_swap), f"{r.delta:.1f}"] for _, r in D["ext1"].iterrows()]
table(doc, ["Compound", "Structure", "Native cofactor", "Native score", "Swapped score", "Δ"], rows, size=7)

# ---------------- Extension 2 ----------------
_a = D["aud2"]
heading(doc, "Table S16. Censoring-aware benchmark: cohort audit and verified metrics", 1)
caption(doc, "Table S16a.", "Composition of the 184-compound paired set.")
cc = _a["censor_type_counts"]
rows = [
 ["Total paired compounds", str(_a["n_total"])],
 ["Exact MIC", str(cc["exact"])],
 ["MIC right-censored (MIC > X; pMIC left-censored)", str(cc["right_censored_MIC (MIC > X; pMIC left-censored)"])],
 ["MIC > thresholds (µg/mL): count", "; ".join(f"{k}: {v}" for k, v in _a["right_censored_MIC_threshold_counts"].items())],
 ["MIC left-censored (MIC ≤ X; pMIC right-censored)", str(cc["left_censored_MIC (MIC <= X; pMIC right-censored)"])],
 ["MIC ≤ thresholds (µg/mL): count", "; ".join(f"{k}: {v}" for k, v in _a["left_censored_MIC_threshold_counts"].items())],
 ["Bemis–Murcko scaffolds, n = 134 / n = 184", f"{_a['scaffolds_134']} / {_a['scaffolds_184']}"],
 ["Scaffolds added by censored compounds", str(_a["scaffolds_added"])],
 ["Censored compounds on new scaffolds", str(_a["censored_compounds_on_new_scaffolds"])],
 ["Active at MIC ≤ 8 µg/mL, n = 184", f"{int(M2('n184_all','CoxGB_D').n_active_le8)}/{_a['n_total']}"],
 ["Comparable pairs, n = 184 / n = 134", f"{int(M2('n184_all','CoxGB_D').n_comparable_pairs):,} / {int(M2('n134_exact','CoxGB_D').n_comparable_pairs):,}"],
]
table(doc, ["Item", "Value"], rows, size=8)
names = {"raw_Rplus_4CV0": "Raw R+ 4CV0 Vina score", "raw_Rplus_4ALI": "Raw R+ 4ALI Vina score", "raw_Rplus_boltzmann": "Raw R+ Boltzmann ensemble",
         "harmonic_rank_consensus": "Unfitted harmonic-rank consensus", "pEnz": "pEnz"}
def pname(k): return names.get(k, k.replace("_", " "))
for tag, lab in [("n184_all", "Table S16b."), ("n134_exact", "Table S16c.")]:
    sub = D["met2"][D["met2"].cohort == tag]
    caption(doc, lab, f"Verified censoring-aware metrics, cohort {tag.replace('_', ' ')} (n = {int(sub.n.iloc[0])}). Higher C-index means better concordance. Intervals are 5,000 scaffold-cluster bootstrap 95% confidence intervals.")
    rows = []
    for _, r in sub.iterrows():
        rows.append([pname(r.predictor), str(int(r.n)), str(int(r.n_active_le8)), cci(r), f"{int(r.n_comparable_pairs):,}", aci(r), f3(r.spearman_vs_observed_pMIC_exact_subset, True)])
    bold = tuple(i for i, p in enumerate(sub.predictor) if p == "CoxGB_D")
    table(doc, ["Predictor", "n", "Active MIC ≤ 8 µg/mL", "C-index [95% CI]", "Comparable pairs", "ROC-AUC [95% CI]", "ρ vs observed pMIC (exact subset)"], rows, size=7, bold_rows=bold)

heading(doc, "Table S17. Censoring-aware benchmark: verified paired comparisons", 1)
for tag, lab in [("n184_all", "Table S17a."), ("n134_exact", "Table S17b.")]:
    sub = D["cmp2"][D["cmp2"].cohort == tag]
    caption(doc, lab, f"Paired scaffold-cluster bootstrap comparisons, cohort {tag.replace('_', ' ')}. Δ is model minus baseline.")
    rows = [[r.comparison, f3(r.delta_c, True), dci(r), fpv(r.p_dc), f3(r.delta_auc, True), dai(r), fpv(r.p_da)] for _, r in sub.iterrows()]
    table(doc, ["Comparison", "ΔC", "ΔC 95% CI", "p (ΔC)", "ΔAUC", "ΔAUC 95% CI", "p (ΔAUC)"], rows, size=7)

# ---------------- Extension 3 ----------------
heading(doc, "Table S18. ΔScore_cof detection performance", 1)
caption(doc, "Table S18.", "Detection performance of ΔScore_cof. Overlap: R− pose overlap with reference cofactor coordinates. Rank inflation: top 20% in R− and bottom 50% in R+. Blank cells are undefined because the label has a single class.")
def pc(x): return "—" if pd.isna(x) else f"{x:.3f}"
rows = []
for _, r in D["det"].iterrows():
    rows.append([r.unit, r.label, str(int(r.n)), str(int(r.n_positive)),
                 "—" if pd.isna(r.roc_auc) else auci(r), pc(r.pr_auc),
                 pc(r.sens_at_1_0) if "sens_at_1_0" in r else pc(r["sens_at_1.0"]), pc(r["spec_at_1.0"]), pc(r["ppv_at_1.0"]),
                 pc(r["sens_at_1.5"]), pc(r["spec_at_1.5"]), pc(r["ppv_at_1.5"]),
                 pc(r["sens_at_2.0"]), pc(r["spec_at_2.0"]), pc(r["ppv_at_2.0"])])
table(doc, ["Unit", "Label", "n", "Positive", "ROC-AUC [95% CI]", "PR-AUC", "Sens ≥ +1.0", "Spec ≥ +1.0", "PPV ≥ +1.0", "Sens ≥ +1.5", "Spec ≥ +1.5", "PPV ≥ +1.5", "Sens ≥ +2.0", "Spec ≥ +2.0", "PPV ≥ +2.0"], rows, size=6)

heading(doc, "Table S19. ΔScore_cof summary by structure", 1)
caption(doc, "Table S19.", "Per-structure summary of ΔScore_cof (kcal/mol) and overlap counts.")
rows = [[r.pdb_id, f3(r.spearman_delta_vs_dRminus, True), num(r.median_delta_overlap), num(r.median_delta_no_overlap), str(int(r.n_overlap_lt2A_Rminus)), str(int(r.n_overlap_lt2A_Rplus)), str(int(r.n_rank_inflation)), f3(r.median_delta)] for _, r in D["bypdb"].iterrows()]
table(doc, ["PDB", "Spearman ρ (ΔScore_cof vs R− distance)", "Median ΔScore_cof, overlap", "Median ΔScore_cof, no overlap", "R− overlap < 2.0 Å", "R+ overlap < 2.0 Å", "Rank inflation", "Median ΔScore_cof"], rows, size=7)

heading(doc, "Table S20. External compounds: ΔScore_cof and rank changes", 1)
caption(doc, "Table S20.", "External compounds from Marbán-González et al. (ACS Omega, 2026). Ranks are among 189 compounds (1 = best).")
rows = []
for _, r in D["ext3"].iterrows():
    rows.append([r.ligand_id, r.ligand_name, f2(r.boltzmann_Rminus), f2(r.boltzmann_Rplus), f3(r.delta_score_cof_boltzmann, True), f3(r.delta_score_cof_mean, True),
                 f"#{int(r.rank_boltzmann_Rminus)} → #{int(r.rank_boltzmann_Rplus)}", yn(r.rank_inflation_boltzmann),
                 f"#{int(r.rank_mean_Rminus)} → #{int(r.rank_mean_Rplus)}", yn(r.rank_inflation_mean), f"{int(r.n_pdb_overlap_lt2A_Rminus)}/6"])
table(doc, ["ID", "Compound", "Boltzmann R−", "Boltzmann R+", "ΔScore_cof Boltzmann", "ΔScore_cof mean", "Boltzmann rank R− → R+", "Rank-inflation flag (Boltzmann)", "Mean rank R− → R+", "Rank-inflation flag (mean)", "R− structures with overlap < 2.0 Å"], rows, size=6.5)

heading(doc, "Table S21. cofactor-audit command-line tool", 1)
caption(doc, "Table S21.", "Open-source cofactor-audit package (version 0.1.0, MIT license) included in the data package under cofactor_audit_cli/.")
rows = [
 ["Install", "pip install -e . --no-build-isolation (requires Python ≥ 3.9 and NumPy ≥ 1.22)"],
 ["cofactor-audit receptor", "Audits receptor PDBQT files for missing or duplicated cofactor copies, low cofactor copy counts, unexpected cofactor heavy-atom counts, and stray UNL residues; --strict exits with code 1 if any file is flagged."],
 ["cofactor-audit poses", "Computes the minimum heavy-atom distance from each docked pose (first MODEL) to the reference cofactor heavy atoms and flags poses below --cutoff (default 2.0 Å)."],
 ["cofactor-audit delta-score", "Matches R+ and R− score tables, computes ΔScore_cof = Score(R+) − Score(R−), within-receptor ranks, and rank collapse; flags ΔScore_cof ≥ threshold or rank inflation."],
 ["Tests", "python -m pytest -q: 13/13 tests passed."],
 ["Interpretation", "ΔScore_cof is a diagnostic of receptor preparation and pose placement, not a binding free energy."],
]
table(doc, ["Item", "Description"], rows, size=8)

doc.save(OUT)
print("si saved", OUT, "exh", exh is not None)
