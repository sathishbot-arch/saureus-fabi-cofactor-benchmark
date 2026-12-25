import sys, json
sys.path.insert(0, "/workspace/abr-fabi-q1/revision_phase2/scripts")
sys.path.insert(0, "/workspace/abr-fabi-q1/integration_v3/scripts")
from ext_common import *
from docx_helpers import *
import pandas as pd, numpy as np
from docx import Document
from docx.shared import Inches

B = "/workspace/abr-fabi-q1"
P1 = B + "/revision_phase1/results"
PKG = B + "/revision_phase1/pkg/ABR_FabI_JCIM_Data_Package"
FIG = B + "/revision_phase2/figures"
GA = B + "/revision_phase2/ABR_FabI_JCIM_Graphical_Abstract_Canva.png"
OUT = B + "/jcim_submission/ABR_FabI_JCIM_Manuscript.docx"
EXH = B + "/revision_phase1/exhaustiveness_summary.csv"

cb = pd.read_csv(f"{P1}/cluster_bootstrap_all_models.csv")
pc = pd.read_csv(f"{P1}/paired_cluster_bootstrap_comparisons.csv")
bed = pd.read_csv(f"{P1}/bedroc_prevalence_null.csv")
sens = pd.read_csv(f"{P1}/sensitivity_scenarios_comparisons.csv")
sensm = pd.read_csv(f"{P1}/sensitivity_scenarios_metrics.csv")
lodo = pd.read_csv(f"{P1}/lodo_metrics.csv").set_index("model")
lodoc = pd.read_csv(f"{P1}/lodo_comparisons.csv")
enz = pd.read_csv(f"{P1}/enzyme_informed_scaffold_cv.csv").set_index("predictor")
rd = pd.read_csv(f"{P1}/redocking_rank_breakdown.csv")
t1 = pd.read_csv(f"{PKG}/tables_jcim/Table1_redocking_clean.csv")
t2 = pd.read_csv(f"{PKG}/tables_jcim/Table2_gate1_clean.csv")
t4 = pd.read_csv(f"{PKG}/tables_jcim/Table4_external_clean.csv")
s1 = pd.read_csv(f"{PKG}/tables_jcim/TableS1_receptor_audit_clean.csv")
aud = pd.read_csv(f"{P1}/endpoint_audit.csv")

def M(target, pred):
    return cb[(cb.target == target) & (cb.predictor == pred)].iloc[0]
def C(prefix):
    hit = pc[pc.comparison.str.startswith(prefix)]
    assert len(hit) >= 1, prefix
    return hit.iloc[0]
def BD(target, pred):
    return bed[(bed.target == target) & (bed.predictor == pred)].iloc[0]
def S(scenario, comparison):
    hit = sens[(sens.scenario == scenario) & (sens.comparison == comparison)]
    assert len(hit) == 1, (scenario, comparison)
    return hit.iloc[0]
def sg(x): return f3(float(x), True)
def iv(r, a="scaffold_ci_lo", b="scaffold_ci_hi"): return f"[{sg(r[a])}, {sg(r[b])}]"
def ivc(r): return f"[{sg(r.ci_lo)}, {sg(r.ci_hi)}]"

dET = M("pMIC", "D_ExtraTrees"); cET = M("pMIC", "C_ExtraTrees")
harm = M("pMIC", "baseline_harmonic_consensus"); raw4 = M("pMIC", "baseline_raw_4CV0"); rawA = M("pMIC", "baseline_raw_4ALI")
penz = M("pMIC", "baseline_pEnz")
dR = M("delta_pActivity", "D_Ridge"); cR = M("delta_pActivity", "C_Ridge"); cETd = M("delta_pActivity", "C_ExtraTrees")
dc_p = C("pMIC D vs C, same estimator (ExtraTrees)")
dc_praw = C("pMIC D (ExtraTrees) vs raw 4CV0 score")
dc_pali = C("pMIC D (ExtraTrees) vs raw 4ALI score")
dc_ph = C("pMIC D (ExtraTrees) vs unfitted harmon")
dc_d = C("delta_pActivity D vs C, same estimator (Ridge)")
dc_dbest = C("delta_pActivity D (Ridge) vs C (ExtraT")
enzD = C("pMIC pEnz+shift(D) vs pEnz+mean shift")
bD = BD("delta_pActivity", "D_Ridge"); bP = BD("pMIC", "D_ExtraTrees")
s3 = S("S3_IC50_only_enzyme_endpoint", "delta_pActivity D vs C (Ridge)")
s6 = S("S6_exclude_MW_gt_700", "delta_pActivity D vs C (Ridge)")
s2 = S("S2_pMIC_median_of_logs", "delta_pActivity D vs C (Ridge)")
s7 = S("S7_unflagged_IC50only_exclude_MW_gt_700", "delta_pActivity D vs C (Ridge)")
s5 = S("S5_unflagged_MIC_records_median_of_logs", "delta_pActivity D vs C (Ridge)")

exh = pd.read_csv(EXH) if __import__("os").path.exists(EXH) else None

AFF = "Centro de Investigación en Ciencia Aplicada y Tecnología Avanzada (CICATA), Unidad Altamira, Instituto Politécnico Nacional (IPN), Km 14.5 Carretera Tampico–Puerto Industrial Altamira, Altamira, Tamaulipas 89600, Mexico"
TITLE = ("Cofactor Retention in //Staphylococcus aureus// FabI Docking and Scaffold-Split Benchmarking of Whole-Cell pMIC and ΔpActivity")

doc = Document()
setup(doc, margin=1.0)
footer_page_numbers(doc, "JCIM submission — S. K. Kamaraj")

para(doc, TITLE, align="center", bold=True, size=16, space_after=10)
para(doc, "Sathish Kumar Kamaraj*", align="center", size=12, space_after=2)
para(doc, "Professor Titular C (Senior grade)", align="center", size=11, space_after=0)
para(doc, AFF, align="center", size=11, space_after=4)
para(doc, "ORCID: 0000-0001-5145-6962", align="center", size=11, space_after=0)
para(doc, "*Corresponding Author. E-mail: skamaraj@ipn.mx", align="center", size=11, space_after=10)

heading(doc, "Abstract", 1)
abstract = (
 f"Target-level potency against the //S. aureus// enoyl-ACP reductase FabI often fails to translate into whole-cell activity. "
 f"We compared cofactor-removed (R−) and cofactor-retained (R+) receptors prepared from the same six inhibitor-bound FabI crystal structures, and benchmarked structure- and descriptor-guided models of whole-cell pMIC and of the enzyme-to-cell gap ΔpActivity = pMIC − pEnz, where pEnz is the pooled enzyme potency from IC₅₀ and Kᵢ records. "
 f"The benchmark comprised 184 paired ChEMBL enzyme–MIC inhibitors, of which n = 134 had exact MIC values (53 Bemis–Murcko scaffolds). "
 f"Native-ligand redocking recovered the crystallographic pose at rank 1 in 6/6 R+ structures but in 0/6 R− structures; in R− 4D44 and 4ALK the native pose was present at rank 2, so the R− failure combines sampling and ranking. "
 f"Across 1,134 top-ranked poses per state, 98.3% of R− poses and 1.2% of R+ poses overlapped the reference cofactor coordinates; all 14 R+ overlaps came from four compounds heavier than 700 Da. "
 f"Under 5-fold scaffold-split cross-validation, the incremental value of docking features for pMIC was negligible: Model D (ExtraTrees) reached ρ = {sg(dET.rho)} (scaffold-cluster 95% CI {iv(dET)}; R² = {sg(dET.R2)}), and the paired comparison with descriptor-only Model C gave Δρ = {sg(dc_p.delta_rho)} (p = {dc_p.p:.2f}). "
 f"Model D did not exceed the raw R+ 4CV0 Vina score (Δρ = {sg(dc_praw.delta_rho)}, p = {dc_praw.p:.2f}) or the unfitted harmonic-rank consensus (ρ = {sg(harm.rho)} {iv(harm)}). "
 f"For ΔpActivity, Model D (Ridge) reached ρ = {sg(dR.rho)} {iv(dR)}, R² = {sg(dR.R2)}, and ROC-AUC = {dR.AUC:.3f} for ΔpActivity ≥ −1.5; BEDROC₂₀ was {bD.BEDROC20:.3f} versus a prevalence-matched null mean of {bD.null_mean:.3f} (p = {bD.empirical_p:.3f}). "
 f"The matched Ridge comparison with Model C gave Δρ = {sg(dc_d.delta_rho)} (p = {dc_d.p:.3f}), but the comparison with the best Model C estimator was not significant (Δρ = {sg(dc_dbest.delta_rho)}, p = {dc_dbest.p:.2f}), and the Ridge gain reversed when the enzyme endpoint was restricted to IC₅₀ records (Δρ = {sg(s3.delta_rho)}, p = {s3.p:.2f}). "
 f"The ΔpActivity result is therefore suggestive and estimator-dependent. Four natural products and chloramphenicol from a 2026 //ACS Omega// study lay outside the benchmark chemical neighborhood and are treated as out-of-domain extrapolation examples. No wet-lab validation or independent prospective dataset was available."
 f" Three extensions were added. First, swapping the cofactor redox state (NAP ↔ NDP) on the same six R+ backbones left all {len(D['maps'])} Vina affinity maps identical ({int(D['maps'].n_grid_points_differ.sum())} differing grid points) and all {D['sum1']['n_score_identical']:,}/{D['sum1']['n_pairs']:,} screened poses unchanged (maximum |ΔScore| = {D['sum1']['max_abs_score_diff']:.3f} kcal/mol), whereas native NDP structures (4CV1, 4CV0; mean {f2(D['ctx'].mean_swap)} kcal/mol) and native NAP structures (4D44, 4ALK, 6YUR, 4ALI; mean {f2(D['ctx'].mean_native)} kcal/mol) differed (Wilcoxon p = {fpv(D['ctx'].p)}). Vina therefore does not distinguish the cofactor redox state; the native difference reflects protein conformation. "
 f"Second, censoring-aware modeling of all {D['aud2']['n_total']} paired compounds ({D['aud2']['scaffolds_184']} scaffolds) gave a gradient-boosted Cox Model D (CoxGB D) censoring-aware C-index of {cci(M2('n184_all','CoxGB_D'))} and ROC-AUC of {aci(M2('n184_all','CoxGB_D'))} for MIC ≤ 8 µg/mL, above the raw R+ 4CV0 Vina score (ΔC = {f3(C2('n184_all','CoxGB D vs raw R+ 4CV0').delta_c, True)}, p = {fpv(C2('n184_all','CoxGB D vs raw R+ 4CV0').p_dc)}) and the unfitted harmonic-rank consensus (ΔC = {f3(C2('n184_all','CoxGB D vs harmonic consensus').delta_c, True)}, p = {fpv(C2('n184_all','CoxGB D vs harmonic consensus').p_dc)}); the gain over descriptor-only CoxGB C was not significant (ΔC = {f3(C2('n184_all','D vs C (CoxGB)').delta_c, True)}, p = {fpv(C2('n184_all','D vs C (CoxGB)').p_dc)}), and measured pEnz remained higher (C-index {cci(M2('n184_all','pEnz'))}). "
 f"Third, ΔScore_cof = Score(R+) − Score(R−) detected overlap with reference cofactor coordinates below 2.0 Å with ROC-AUC {auci(DT('pose_pair_1134','overlap_lt2A_Rminus'))} and rank inflation with ROC-AUC {auci(DT('pose_pair_1134','rank_inflation'))} per pose pair and {auci(DT('compound_189_boltzmann','rank_inflation_boltzmann'))} for Boltzmann-weighted compound scores; it is released as the open-source cofactor-audit command-line tool."
)
para(doc, abstract, align="justify", size=10)
para(doc, "**Keywords:** //Staphylococcus aureus//; FabI; molecular docking; cofactor; NADP⁺/NADPH; scaffold split; whole-cell activity; applicability domain", size=10)

heading(doc, "Graphical Abstract", 2)
picture(doc, GA, 3.25)

heading(doc, "1. Introduction", 1)
para(doc, "Methicillin-resistant //Staphylococcus aureus// (MRSA) remains a major health threat and motivates the search for antibacterial scaffolds that act on essential pathways [2,3]. The type II fatty acid synthesis pathway is required for membrane biogenesis, and its enoyl-acyl carrier protein reductase, FabI, has been validated in //S. aureus// by inhibitors such as AFN-1252 and CG400549 [5–8]. Structural studies show that the nicotinamide cofactor (NADPH or NADP⁺) forms part of the catalytic pocket together with Tyr157 and Lys164, and high-affinity FabI inhibitors typically contact both Tyr157 and the cofactor [7–10].", align="justify")
para(doc, "Compounds that inhibit a purified target can nevertheless fail in whole cells because of envelope permeation, limited accumulation, or efflux [2,3]. Richter et al. derived compound-accumulation rules in Gram-negative //Escherichia coli// [4]; those rules are cited here only as Gram-negative precedent. No uptake, efflux, or intracellular-residence measurements were made in the present study, so Access–Binding–Retention (ABR) descriptors are treated as a descriptor-level hypothesis about whole-cell activity, not as measured cellular processes.", align="justify")
para(doc, "Marbán-González et al. (2026) [1] reported virtual screening and experimental testing of plant natural products against //S. aureus// FabI. Their published account describes docking both in the presence of NADPH and in the absence of the cofactor, using PDB 4CV0. We do not attribute our cofactor-deletion protocol to that study. The natural products are used here only as out-of-domain extrapolation examples; whole-cell MIC values alone cannot establish an alternative mechanism.", align="justify")
para(doc, "Here we ask two narrower questions. First, does retaining the crystallographic NADP⁺/NADPH cofactor change native-pose recovery and pose placement relative to the same receptor with the cofactor removed? Second, under Bemis–Murcko scaffold splits, do cofactor-retained docking features add predictive value for whole-cell pMIC or ΔpActivity beyond molecular descriptors and beyond simple docking baselines? Both members of each receptor pair were prepared from the same inhibitor-bound coordinates, so we use the operational labels cofactor-removed (R−) and cofactor-retained (R+) rather than experimental apo and holo states, which can differ in conformation. During receptor quality control, an earlier preparation had left a duplicate cofactor copy written as an UNL residue; all receptors were rebuilt and audited, and every docking result reported here comes from the cleaned receptors.", align="justify")
para(doc, "Three extensions address questions left open by this comparison. First, because the six crystal structures contain either NADP⁺ (NAP) or NADPH (NDP), we tested whether the cofactor redox state itself changes Vina scores by swapping NAP and NDP on identical protein backbones. Second, because 50 of the 184 paired compounds have censored MIC values and were excluded from the exact-MIC benchmark, we modeled all 184 compounds with censoring-aware concordance and with Tobit and Cox models. Third, we asked whether the score difference between R+ and R− docking can flag poses that overlap the reference cofactor coordinates, and we packaged this check as an open-source command-line tool.", align="justify")
picture(doc, f"{FIG}/Figure1_workflow.png", 6.5)
caption(doc, "Figure 1.", "Study design. Curated ChEMBL and PDB inputs; comparison of cofactor-removed (R−) and cofactor-retained (R+) receptors; scaffold-split benchmark of nested feature sets A–D; and out-of-domain external compounds. The outcome strip reports the audited structural result and the scaffold-cluster benchmark.")

heading(doc, "2. Methods", 1)
heading(doc, "2.1 Benchmark Curation and Endpoint Definitions", 2)
n_ic50 = int((aud.enzyme_types == "IC50").sum()); n_both = int((aud.enzyme_types == "IC50+Ki").sum()); n_ki = int((aud.enzyme_types == "Ki").sum())
diff = (aud.pMIC_log_median - aud.pMIC_archived).abs()
n_diff = int((diff > 1e-4).sum())
para(doc, f"Biochemical and whole-cell records for //S. aureus// FabI (ChEMBL target CHEMBL3994) were paired by standardized canonical SMILES. The paired set contained 184 inhibitors, of which n = 134 had exact MIC values (94 actives at MIC ≤ 8 µg/mL). The local ChEMBL extracts are dated 23 December 2026; the original download logs do not record a ChEMBL release identifier, so no release number is asserted. Enzyme potency was pooled across IC₅₀ and Kᵢ records and is denoted pEnz. Of the 134 compounds, {n_ic50} have IC₅₀ records only, {n_both} have both IC₅₀ and Kᵢ records, and {n_ki} have Kᵢ records only. The archived whole-cell endpoint is the negative logarithm of the median MIC expressed on a molar scale after conversion from µg/mL, which is not identical to the median of the logarithms. The two definitions differed by more than 0.0001 log units for {n_diff} compounds (maximum absolute difference {diff.max():.3f}). ΔpActivity was defined as pMIC − pEnz. Five external compounds from Marbán-González et al. [1]—kaurenoic acid, taxoquinone, botogenin, hecogenin acetate, and chloramphenicol—were standardized in the same way. In Table 1 of that paper, chloramphenicol is reported at pMIC 4.66 (MIC 7.0 µg/mL; 2.16 × 10⁻⁵ M) on ATCC 29213 and on 23MR, matching the value stored in our data package.", align="justify")

heading(doc, "2.2 Receptor Preparation", 2)
para(doc, "Six //S. aureus// FabI structures were used: 4D44 (1.80 Å, NAP, JA3) [9], 4ALK (1.90 Å, NAP, E9P) [7], 4CV1 (1.95 Å, NDP, PT6) [8], 6YUR (1.96 Å, NAP, F9T) [10], 4ALI (2.10 Å, NAP, triclosan) [7], and 4CV0 (2.20 Å, NDP, PT6) [8]. 4CV0 and 4CV1 share the native ligand PT6. Chain A was retained, waters and co-crystallized inhibitors were removed, and hydrogens were added. An initial conversion removed the bound cofactor; those files were retained as the cofactor-removed (R−) state. A later preparation contained a duplicate cofactor written as UNL. All twelve receptors were rebuilt and audited. Each R− receptor contains 0 cofactor atoms and 0 UNL atoms, and each R+ receptor contains one NADP⁺/NADPH copy of 48 heavy atoms plus 7 polar hydrogens (55 PDBQT atoms) and 0 UNL atoms (Table S1). The SEQADV records annotate an engineered Leu2Val substitution in 4D44, 4ALK, 4CV1, 4ALI, and 4CV0, but not in 6YUR; residue 2 is unresolved in chain A of 4D44, 4ALK, 4ALI, and 4CV0. Protonation was assigned during preparation, but preparation logs do not independently verify a pH 7.4 microstate, so protonation is treated as a limitation. Ligand ionization descriptors are rule-based proxies, not pKa-computed charges.", align="justify")

heading(doc, "2.3 Docking and Pose Geometry", 2)
para(doc, "Ligand conformers were generated with RDKit ETKDGv3 (seed 42), minimized with MMFF94, and converted to PDBQT. Docking used AutoDock Vina 1.2.7 [12,13] with seed 42 and a 20 × 20 × 20 Å grid centered on each native inhibitor. Screening used exhaustiveness 4 and requested n_poses = 3; the saved screening files contain only the top-ranked pose, so the number of poses actually returned during screening cannot be recovered from those files. For ligands with molecular weight above 700 Da, max_evals was capped at 40,000. Native-ligand redocking used exhaustiveness 16 and requested n_poses = 9; R+ 4D44 returned 7 poses and R+ 4ALK returned 8, while the other redocking runs returned 9. Success was a top-1 heavy-atom RMSD below 2.0 Å. Overlap with reference cofactor coordinates was defined as a minimum heavy-atom distance below 2.0 Å to the cofactor atoms of the corresponding crystal structure; for R− receptors this is the position occupied by the cofactor in the crystal. A positive Vina score (kcal/mol) was recorded separately as an empirical indicator of steric clash and was not treated as a binding free energy. The Vina score is an empirical docking score and is not denoted ΔG.", align="justify")

heading(doc, "2.4 Nested Models and Scaffold-Split Cross-Validation", 2)
para(doc, "Four nested feature sets were built from the R+ docking results for the n = 134 exact-MIC compounds. Model A is the single-PDB R+ 4CV0 Vina score (1 feature). Model B contains six per-PDB R+ scores, ensemble aggregates, cofactor-subset score differences, Tyr157-OH, cofactor and nicotinamide distances, and a clash count (13 features). Model C contains Access–Retention descriptors: molecular weight, RDKit MolLogP, TPSA, hydrogen-bond donors and acceptors, rotatable bonds, Fsp3, QED, BertzCT, LabuteASA, NPR1, NPR2, globularity, PBF, rotatable-bond fraction, aromatic rings, rule-based ionization flags and the rule-based ionization proxy, MolLogP/TPSA, and an amphiphilic proxy (23 features). Model D is the structure- and descriptor-guided combination B + C (36 features). A and C are distinct feature sets; only D contains both B and C. Compounds were split by Bemis–Murcko scaffold [15] into five GroupKFold folds (27, 27, 27, 27, 26; 53 scaffolds). Median imputation and, for linear models, standardization were fitted within each training fold. RidgeCV and ElasticNetCV selected penalties by internal cross-validation that was not scaffold-grouped; the outer evaluation folds remained scaffold-disjoint. Random forest, ExtraTrees, and histogram gradient boosting used random_state 42. All 40 outer-fold model rows (4 feature sets × 5 estimators × 2 targets) are reported in the Supporting Information. Because the best estimator was identified from the same out-of-fold predictions used for evaluation, best-estimator comparisons are interpreted cautiously.", align="justify")

heading(doc, "2.5 Statistics, Enrichment, and Sensitivity Analyses", 2)
para(doc, "Performance was measured by Spearman ρ, Pearson r, R², RMSE, MAE, ROC-AUC, and BEDROC (α = 20) [14]. For pMIC, actives were MIC ≤ 8 µg/mL (94/134). For ΔpActivity, the classification threshold was ΔpActivity ≥ −1.5 (103/134). BEDROC chance performance depends on prevalence, so BEDROC₂₀ was compared with a prevalence-matched Monte Carlo null (20,000 random rankings). Confidence intervals and paired Δρ tests used 5,000 bootstrap resamples of the 53 scaffolds, keeping all compounds of a resampled scaffold together. These intervals are conditional on the stored out-of-fold predictions and do not include uncertainty from refitting. Sensitivity analyses refitted the scaffold-split models after replacing pMIC by the median of logarithms, restricting the enzyme endpoint to IC₅₀-only values, excluding MIC records flagged for overexpression, resistance selection, or data-validity comments, and excluding the four compounds above 700 Da. Leave-one-document-out cross-validation held out one ChEMBL source document at a time. An enzyme-potency-informed correction, pEnz plus a training-fold shift learned from Model C or Model D, was compared with pEnz plus the training-fold mean shift. The applicability-domain diagnostic was the 2048-bit ECFP4 nearest-neighbor Tanimoto similarity to the n = 134 benchmark; Tmax < 0.30 is a heuristic warning and was not calibrated against held-out error.", align="justify")


heading(doc, "2.6 Opposite-Redox Cofactor Swap on Identical Backbones", 2)
para(doc, f"For each of the six R+ receptors, the protein PDBQT records were kept unchanged and only the cofactor was replaced: the same crystallographic cofactor heavy-atom coordinates were retyped with the opposite nicotinamide redox template (NAP → NDP for 4D44, 4ALK, 6YUR, and 4ALI; NDP → NAP for 4CV1 and 4CV0) using RDKit and Meeko. The swapped cofactors kept 48 heavy atoms and 7 polar hydrogens, the protein records were identical to the native R+ receptors, and the maximum heavy-atom coordinate deviation between swapped and native cofactors was {D['raudit'].max_heavy_coord_dev_swap_vs_native_A.max():.1f} Å. The {D['maps'].groupby('pdb_id').size().iloc[0]} AutoDock Vina 1.2 affinity maps of each receptor ({int(D['maps'].n_grid_values.iloc[0]):,} grid points per map) were compared by SHA-256 hash and by grid-point differences. Native ligands were redocked into native and swapped R+ receptors (exhaustiveness 16, n_poses = 9, seed 42), and all 189 compounds were screened in the six swapped receptors with the screening settings of Section 2.3. Scores were compared pairwise with the native R+ screen. As context, per-ligand mean native R+ scores of the two native NDP structures (4CV1, 4CV0) were compared with those of the four native NAP structures (4D44, 4ALK, 6YUR, 4ALI) by a paired Wilcoxon signed-rank test.", align="justify")

heading(doc, "2.7 Censoring-Aware Modeling of All 184 Paired Compounds", 2)
_a = D["aud2"]
para(doc, f"The paired set of {_a['n_total']} compounds contains {_a['censor_type_counts']['exact']} compounds with exact MIC values, {_a['censor_type_counts']['right_censored_MIC (MIC > X; pMIC left-censored)']} compounds reported as MIC > 20–200 µg/mL (MIC right-censored; pMIC left-censored), and {_a['censor_type_counts']['left_censored_MIC (MIC <= X; pMIC right-censored)']} compounds reported as MIC ≤ 0.016–0.063 µg/mL (MIC left-censored; pMIC right-censored). These {_a['n_total']} compounds span {_a['scaffolds_184']} Bemis–Murcko scaffolds, {_a['scaffolds_added']} more than the {_a['scaffolds_134']} scaffolds of the exact-MIC set. The activity label MIC ≤ 8 µg/mL could be assigned to every compound ({M2('n184_all','CoxGB_D').n_active_le8}/{_a['n_total']} active). Feature sets A–D were the same as in Section 2.4. Three censoring-aware estimators were fitted under five-fold Bemis–Murcko scaffold cross-validation: a ridge-penalized Tobit model with a Gaussian censored likelihood [16], an L2-penalized Cox proportional-hazards model [17], and gradient-boosted Cox models (CoxGB), the latter two implemented in scikit-survival [18]. The Cox models used MIC as the time variable, treated MIC right-censoring as censoring, and entered the four MIC left-censored compounds as events at their bound. A ridge model that treated censored bounds as exact values was included as a naive reference. Regularization was selected by inner scaffold-grouped cross-validation. Out-of-fold predictions were scored with a censoring-aware interval concordance (C-index), in which a pair is comparable when the observed bounds establish which compound is more active and higher predicted pMIC is better, and with ROC-AUC for MIC ≤ 8 µg/mL. Confidence intervals and paired differences used 5,000 bootstrap resamples of the scaffolds. The same procedure was repeated on the {_a['censor_type_counts']['exact']} exact-MIC compounds. Spearman ρ with observed pMIC was computed on the exact-MIC subset.", align="justify")

heading(doc, "2.8 ΔScore_cof Detector and the cofactor-audit Tool", 2)
para(doc, "For each top-ranked pose pair, ΔScore_cof was defined as the R+ Vina score (kcal/mol) minus the R− Vina score (kcal/mol) of the same ligand in the same structure, so that a positive value means the ligand scored more favorably with the cofactor removed. ΔScore_cof was evaluated as a detector of overlap with reference cofactor coordinates below 2.0 Å in the R− pose and of rank inflation, defined as a rank in the top 20% in R− and in the bottom 50% in R+ within the same structure. Compound-level ΔScore_cof used Boltzmann-weighted and mean ensemble scores. Detection was summarized by ROC-AUC with bootstrap confidence intervals, and by sensitivity, specificity, and positive predictive value at ΔScore_cof ≥ +1.0, +1.5, and +2.0 kcal/mol. The five external compounds were scored in the same way. The receptor, pose-overlap, and ΔScore_cof checks were implemented in the MIT-licensed Python package cofactor-audit (commands receptor, poses, and delta-score), which depends only on NumPy.", align="justify")

heading(doc, "3. Results and Discussion", 1)
heading(doc, "3.1 Benchmark Landscape", 2)
feat = pd.read_csv(f"{PKG}/gate2/gate2_chembl134_abr_features.csv")
from scipy.stats import spearmanr, pearsonr
rho_ep = spearmanr(feat.pIC50, feat.pMIC).statistic
r2_ep = pearsonr(feat.pIC50, feat.pMIC).statistic ** 2
para(doc, f"Across the n = 134 exact-MIC inhibitors (Figure 2), pEnz correlated with whole-cell pMIC (Spearman ρ = {rho_ep:+.3f}; Pearson r² = {r2_ep:.3f}). This association does not by itself identify the unexplained fraction as a permeability effect. Three compounds were potent enzyme inhibitors with weak whole-cell activity under the pooled definition (pEnz ≥ 6.5 and MIC ≥ 16 µg/mL): CHEMBL3322721, CHEMBL4204517, and CHEMBL5527839. CHEMBL4204517 has IC₅₀-only pIC₅₀ = {aud.set_index('molecule_chembl_id').loc['CHEMBL4204517','pIC50_only']:.3f} and pooled pEnz = {aud.set_index('molecule_chembl_id').loc['CHEMBL4204517','pEnz']:.3f}, so it meets the pooled threshold but not the IC₅₀-only threshold. Strain-stratified comparisons were not re-audited record by record for comparable assay backgrounds and are not used as evidence here. The five external compounds had ECFP4 Tmax values of {t4.Tmax_134.min():.3f}–{t4.Tmax_134.max():.3f}.", align="justify")
picture(doc, f"{FIG}/Figure2_benchmark_landscape.png", 6.5)
caption(doc, "Figure 2.", "Benchmark landscape (n = 134). (A) pEnz versus whole-cell pMIC, separated by enzyme-record type; circled compounds are potent under the pooled enzyme definition but weak in whole cells. (B) ECFP4 multidimensional scaling, with the five external compounds. (C) Distribution of ΔpActivity, with the classification threshold −1.5. (D) RDKit MolLogP versus TPSA.")

heading(doc, "3.2 Cofactor-Removed versus Cofactor-Retained Docking", 2)
rm = rd[rd.state == "Rminus"]; rp = rd[rd.state == "Rplus"]
para(doc, f"Native-ligand redocking separated the two receptor preparations (Table 1, Figure 3A). R+ receptors recovered the crystallographic pose at rank 1 in 6/6 structures (top-1 RMSD {rp.top1_rmsd.min():.2f}–{rp.top1_rmsd.max():.2f} Å). R− receptors passed at rank 1 in 0/6 structures (top-1 RMSD {rm.top1_rmsd.min():.2f}–{rm.top1_rmsd.max():.2f} Å). In R− 4D44 and 4ALK, a pose below 2.0 Å was recovered at rank 2 ({rm.set_index('pdb').loc['4D44','best_rmsd']:.2f} and {rm.set_index('pdb').loc['4ALK','best_rmsd']:.2f} Å), so sampling succeeded but ranking placed another pose first. The other four R− structures did not contain a pose below 2.0 Å among the returned poses. 4CV0 and 4CV1 share PT6, so these two redocking outcomes are not fully independent ligand tests.", align="justify")

caption(doc, "Table 1.", "Native-ligand redocking in cofactor-removed (R−) and cofactor-retained (R+) receptors. Pass: top-1 heavy-atom RMSD < 2.0 Å.")
hdr = ["PDB", "Cofactor", "Ligand", "R− top-1 RMSD (Å)", "R− best RMSD (Å)", "R− first rank < 2 Å", "R+ top-1 RMSD (Å)", "R+ poses returned", "R+ result"]
rows = []
for pdb in ["4D44", "4ALK", "4CV1", "6YUR", "4ALI", "4CV0"]:
    a = rm.set_index("pdb").loc[pdb]; h = rp.set_index("pdb").loc[pdb]
    fr = "—" if pd.isna(a.first_rank_below_2A) else str(int(a.first_rank_below_2A))
    rows.append([pdb, a.cofactor, a.native_ligand, f"{a.top1_rmsd:.2f}", f"{a.best_rmsd:.2f}", fr, f"{h.top1_rmsd:.2f}", str(int(h.poses_returned)), "pass" if h.top1_pass else "fail"])
table(doc, hdr, rows, size=8)

poses = pd.read_csv(f"{B}/reviewer_feedback_audit/zip1/Analysis/results/pose_check.csv")
pa = 100 * poses[poses.state == "truly_apo"].overlap.mean()
ph = 100 * poses[poses.state == "single_cofactor_true_holo"].overlap.mean()
para(doc, f"Pose placement explains the redocking difference (Figure 3B). Of 1,134 top-ranked poses per state, {pa:.1f}% of R− poses and {ph:.1f}% of R+ poses overlapped the reference cofactor coordinates (median distances {poses[poses.state=='truly_apo'].distance_A.median():.2f} and {poses[poses.state=='single_cofactor_true_holo'].distance_A.median():.2f} Å). The 1,134 poses are repeated observations on 189 compounds, not independent replicates. All 14 R+ overlaps came from four compounds heavier than 700 Da: CHEMBL5268393 (6 poses), CHEMBL524665 (5), CHEMBL525803 (2), and CHEMBL1682259 (1) (Figure 3D).", align="justify")

# table 2 subset
caption(doc, "Table 2.", "Spearman correlation of raw docking scores with whole-cell pMIC on the n = 134 exact-MIC set. These are unfitted scores, not supervised Model A.")
hdr = ["Score", "R− ρ(pMIC)", "R+ ρ(pMIC)", "R+ 95% CI", "R+ ROC-AUC", "R+ BEDROC₂₀"]
rows = []
for _, r in t2.iterrows():
    name = str(r.Method).replace("vina_", "").replace("ensemble_", "ensemble ").replace("_kcal_mol", "").replace("_", " ")
    rows.append([name, sg(r.Apo_rho_pMIC), sg(r.Holo_rho_pMIC), f"[{sg(r.Holo_pMIC_CI_lo)}, {sg(r.Holo_pMIC_CI_hi)}]", f"{r.Holo_AUC:.3f}", f"{r.Holo_BEDROC20:.3f}"])
table(doc, hdr, rows, size=7.5)
para(doc, f"On the exact-MIC benchmark (Table 2, Figure 3C), the strongest single raw R+ score was 4ALI, ρ(pMIC) = {sg(rawA.rho)} with scaffold-cluster 95% CI {iv(rawA)}. Raw R+ 4CV0 gave ρ = {sg(raw4.rho)} {iv(raw4)}. The unfitted R+ harmonic-rank consensus gave ρ = {sg(harm.rho)} {iv(harm)}. Cofactor identity covaries with receptor structure and native ligand, and the two NADPH structures share PT6; the NADP⁺ versus NADPH subset comparison is therefore confounded and is not interpreted as an independent redox preference.", align="justify")
picture(doc, f"{FIG}/Figure3_cofactor_retention.png", 6.5)
caption(doc, "Figure 3.", "Cofactor-state comparison. (A) Native-ligand redocking RMSD; triangles mark the best R− pose among returned poses. (B) Cumulative distribution of the minimum distance to reference cofactor coordinates. (C) Spearman ρ of raw R− and R+ Vina scores with pMIC. (D) The 14 R+ overlaps, all from four compounds above 700 Da.")

heading(doc, "3.3 Scaffold-Split Benchmark of pMIC and ΔpActivity", 2)
para(doc, f"All 40 scaffold-split model rows are given in Table S3. For pMIC, descriptor-only Model C (ExtraTrees) reached ρ = {sg(cET.rho)} {iv(cET)} (R² = {sg(cET.R2)}), and Model D (ExtraTrees) reached ρ = {sg(dET.rho)} {iv(dET)} (R² = {sg(dET.R2)}). The same-estimator comparison D versus C was Δρ = {sg(dc_p.delta_rho)} {ivc(dc_p)}, p = {dc_p.p:.2f}. Model D ExtraTrees versus the raw R+ 4CV0 score gave Δρ = {sg(dc_praw.delta_rho)}, p = {dc_praw.p:.2f}; versus raw R+ 4ALI, Δρ = {sg(dc_pali.delta_rho)}, p = {dc_pali.p:.2f}; versus the unfitted harmonic-rank consensus, Δρ = {sg(dc_ph.delta_rho)}, p = {dc_ph.p:.2f}. A previously highlighted contrast against the anti-correlated fitted single-PDB random forest is not a fair docking baseline, because it changes both the estimator and the inputs, and it is not used as a headline result. Measured pEnz alone ranked pMIC at ρ = {sg(penz.rho)} {iv(penz)}. The enzyme-informed correction pEnz plus a shift learned from Model D reached ρ = {sg(enz.loc['pEnz_plus_shift_from_D_Ridge','rho'])} and R² = {sg(enz.loc['pEnz_plus_shift_from_D_Ridge','R2'])}, compared with ρ = {sg(enz.loc['pEnz_plus_train_mean_shift','rho'])} for pEnz plus the training-fold mean shift (Δρ = {sg(enzD.delta_rho)}, p = {enzD.p:.2f}). Adding docking or descriptor information to measured enzyme potency did not produce a reliable ranking gain.", align="justify")

para(doc, f"For ΔpActivity, Model D (Ridge) was the strongest row: ρ = {sg(dR.rho)} {iv(dR)}, R² = {sg(dR.R2)}, RMSE = {dR.RMSE:.3f}, ROC-AUC = {dR.AUC:.3f} for the threshold ΔpActivity ≥ −1.5 (103/134). BEDROC₂₀ was {bD.BEDROC20:.3f}, against a prevalence-matched null mean of {bD.null_mean:.3f} and 95% null interval [{bD.null_lo:.3f}, {bD.null_hi:.3f}] (empirical p = {bD.empirical_p:.3f}). The matched Ridge comparison with Model C gave Δρ = {sg(dc_d.delta_rho)} {ivc(dc_d)}, p = {dc_d.p:.3f}. The comparison of Model D Ridge with the best Model C estimator (ExtraTrees, ρ = {sg(cETd.rho)}) gave Δρ = {sg(dc_dbest.delta_rho)}, p = {dc_dbest.p:.2f}. The negative R² shows that rank and early-recognition metrics are more favorable than absolute calibration.", align="justify")

caption(doc, "Table 3.", "Scaffold-split out-of-fold performance with scaffold-cluster bootstrap 95% confidence intervals (5,000 resamples of 53 scaffolds).")
hdr = ["Target", "Predictor", "ρ [cluster 95% CI]", "R²", "RMSE", "ROC-AUC", "BEDROC₂₀"]
rows = []
show = [
 ("pMIC", "A_RandomForest", "A RandomForest"),
 ("pMIC", "C_ExtraTrees", "C ExtraTrees"),
 ("pMIC", "D_ExtraTrees", "D ExtraTrees"),
 ("pMIC", "baseline_raw_4CV0", "Raw R+ 4CV0 score"),
 ("pMIC", "baseline_raw_4ALI", "Raw R+ 4ALI score"),
 ("pMIC", "baseline_harmonic_consensus", "Unfitted harmonic-rank consensus"),
 ("pMIC", "baseline_pEnz", "pEnz"),
 ("ΔpActivity", "C_Ridge", "C Ridge"),
 ("ΔpActivity", "C_ExtraTrees", "C ExtraTrees"),
 ("ΔpActivity", "D_Ridge", "D Ridge"),
]
for tgt, pred, lab in show:
    key = "pMIC" if tgt == "pMIC" else "delta_pActivity"
    r = M(key, pred)
    r2 = "—" if str(pred).startswith("baseline") and pred != "baseline_pEnz" else sg(r.R2)
    if pred == "baseline_pEnz":
        r2 = sg(r.R2)
    rows.append([tgt, lab, f"{sg(r.rho)} {iv(r)}", r2, "—" if str(pred).startswith("baseline") and pred != "baseline_pEnz" else f"{r.RMSE:.3f}", f"{r.AUC:.3f}", f"{r.BEDROC20:.3f}"])
table(doc, hdr, rows, size=7.5)
para(doc, "Unfitted docking scores are ranking statistics; their R² and RMSE are not comparable to calibrated regression predictions and are omitted.", size=9)

heading(doc, "3.4 Sensitivity, Document-Held-Out Validation, and Enrichment Nulls", 2)
para(doc, f"The ΔpActivity Ridge gain was sensitive to endpoint definition (Figure 4D). With the alternate pMIC aggregation it remained Δρ = {sg(s2.delta_rho)} (p = {s2.p:.3f}). Restricting the enzyme endpoint to IC₅₀-only records (n = 131) reversed it: Δρ = {sg(s3.delta_rho)} {ivc(s3)}, p = {s3.p:.2f}. Using unflagged MIC records together with the IC₅₀-only endpoint gave Δρ = {sg(s5.delta_rho)}, p = {s5.p:.2f}. Excluding the four compounds above 700 Da (n = 130) reduced the gain to Δρ = {sg(s6.delta_rho)}, p = {s6.p:.2f}. The combined unflagged, IC₅₀-only, and mass-filtered set (n = 127) gave Δρ = {sg(s7.delta_rho)}, p = {s7.p:.2f}. The pMIC D-versus-C ExtraTrees comparison remained near zero in these scenarios.", align="justify")
lc = lodoc[(lodoc.baseline == "offset_mean") & (lodoc.model == "offset_D")].iloc[0]
para(doc, f"Thirteen of 28 source documents span more than one scaffold fold in the filtered document analysis, so scaffold splitting does not fully separate literature sources. In the leave-one-document-out analysis of 110 compounds drawn from a single document each (10 documents; no scaffold overlap between a held-out document and its training set), pIC₅₀ alone reached ρ = {lodo.loc['E','rho']:+.3f} (R² = {lodo.loc['E','R2']:+.3f}), and pIC₅₀ plus the training mean shift reached ρ = {lodo.loc['offset_mean','rho']:+.3f}. Adding a shift learned from Model D gave ρ = {lodo.loc['offset_D','rho']:+.3f}; the document-cluster comparison with the mean shift was Δρ = {sg(lc.delta_rho)}, p = {lc.p:.2f}. Direct models that predicted pMIC from descriptors without using enzyme potency were weaker (ρ = {lodo.loc['E_C','rho']:+.3f} and {lodo.loc['E_D','rho']:+.3f}).", align="justify")
para(doc, f"For pMIC, the prevalence-matched BEDROC₂₀ null (94/134 actives) had mean {bP.null_mean:.3f} and 95% interval [{bP.null_lo:.3f}, {bP.null_hi:.3f}]. Model D ExtraTrees BEDROC₂₀ was {bP.BEDROC20:.3f} (p = {bP.empirical_p:.3f}), whereas the raw R+ 4ALI score reached {BD('pMIC','raw_4ALI').BEDROC20:.3f} (p = {BD('pMIC','raw_4ALI').empirical_p:.4f}) and the harmonic-rank consensus reached {BD('pMIC','harmonic_consensus').BEDROC20:.3f} (p = {BD('pMIC','harmonic_consensus').empirical_p:.3f}).", align="justify")
picture(doc, f"{FIG}/Figure4_scaffold_split_benchmark.png", 6.5)
caption(doc, "Figure 4.", "Scaffold-split benchmark. (A, B) Out-of-fold Spearman ρ with scaffold-cluster 95% confidence intervals for pMIC and ΔpActivity. (C) Paired scaffold-cluster Δρ comparisons. (D) Sensitivity of the ΔpActivity Ridge comparison between Models D and C.")

heading(doc, "3.5 External Natural Products as Out-of-Domain Examples", 2)
para(doc, f"The five external compounds are extrapolation examples, not an independent validation set (Table 4, Figure 5). All had ECFP4 Tmax below 0.30 ({t4.Tmax_134.min():.3f}–{t4.Tmax_134.max():.3f}). In R− docking, botogenin and hecogenin acetate ranked #1 and #2 of 189 by Boltzmann-weighted score. With the cofactor retained, botogenin ranked #40 by Boltzmann-weighted score and #182 by ensemble mean, and hecogenin acetate ranked #173 and #181, respectively. Rank therefore depends on the aggregation rule. Positive R+ Vina scores occurred for botogenin in 2/6 structures and for hecogenin acetate in 1/6. ExtraTrees predictions of pMIC were compressed toward the training range, whereas Ridge extrapolated lower for the lipophilic natural products. These patterns show that docking ranks of distant compounds are preparation- and aggregation-dependent. They do not establish that the natural products act by a non-FabI mechanism.", align="justify")
caption(doc, "Table 4.", "External compounds: applicability-domain similarity, R− and R+ ranks among 189 compounds, positive R+ Vina scores, and out-of-domain pMIC predictions.")
hdr = ["ID", "Compound", "Tmax", "ATCC pMIC", "R− → R+ Boltzmann rank", "R+ mean rank", "Positive R+ scores", "ET / Ridge pMIC"]
rows = []
for _, r in t4.iterrows():
    rows.append([r.ID, r.Compound, f"{r.Tmax_134:.3f}", f"{r.ATCC_pMIC:.2f}", f"#{int(r.Apo_rank_Boltz)} → #{int(r.Holo_rank_Boltz)}", f"#{int(r.Holo_rank_Mean)}", f"{int(r.Clashes)}/6", f"{r.pred_pMIC_ET:.2f} / {r.pred_pMIC_Ridge:.2f}"])
table(doc, hdr, rows, size=7.5)
picture(doc, f"{FIG}/Figure5_external_extrapolation.png", 6.5)
caption(doc, "Figure 5.", "External compounds and document-held-out prediction. (A) R− and R+ ranks. (B) Per-structure R+ Vina scores; circles mark positive scores. (C) Observed versus predicted pMIC. (D) Leave-one-document-out Spearman ρ for pMIC (n = 110).")

# exhaustiveness paragraph placeholder filled if summary exists
heading(doc, "3.6 Exhaustiveness Sensitivity", 2)
if exh is None:
    para(doc, "EXHAUSTIVENESS_PENDING", align="justify")
else:
    bits = []
    for _, r in exh.iterrows():
        bits.append(f"{r.receptor} {str(r.state).replace("R-", "R−")}, exhaustiveness {int(r.exhaustiveness)} versus 4: Spearman ρ = {r.spearman_rho:.3f}, median score shift {r.median_shift:+.3f} kcal/mol, median absolute shift {r.median_abs_shift:.3f} kcal/mol (n = {int(r.n)})")
    para(doc, "A stratified subset of 24 compounds, covering actives, inactives, the five external compounds, and the four compounds above 700 Da, was redocked at exhaustiveness 8 and 16 with seed 42 on R− and R+ 4ALI and 4CV0. " + "; ".join(bits) + ". The median shift was 0.000 kcal/mol in every comparison because most scores were unchanged, but individual high-mass ligands shifted by several kcal/mol, and a few positive scores became more positive at higher exhaustiveness. Rank agreement was lowest for R− 4ALI (ρ = 0.687 at exhaustiveness 8 and 0.684 at exhaustiveness 16). These checks address sampling at the screening exhaustiveness of 4 but do not replace an independent prospective test.", align="justify")


heading(doc, "3.7 Opposite-Redox Cofactor Swap", 2)
_s = D["sum1"]; _c = D["ctx"]
para(doc, f"Swapping NAP and NDP on the same protein backbones did not change any Vina result (Figure 6A, Table 5). All {len(D['maps'])} affinity maps ({D['maps'].groupby('pdb_id').size().iloc[0]} maps × {D['maps'].pdb_id.nunique()} receptors; {int(D['maps'].n_grid_values.iloc[0]):,} grid points each) were identical by SHA-256 hash, with a maximum absolute difference of {D['maps'].max_abs_diff.max():.1f} and {int(D['maps'].n_grid_points_differ.sum())} differing grid points. Native-ligand redocking gave identical top-1 RMSD values and Vina scores in 6/6 structures, and all {_s['n_score_identical']:,}/{_s['n_pairs']:,} screened pose pairs had identical scores and identical pose files (maximum |ΔScore| = {_s['max_abs_score_diff']:.3f} kcal/mol; Spearman ρ = {D['pool'].spearman_native_vs_swap:.4f}). The five external compounds also gave identical native and swapped scores. By contrast, the confounded comparison of native structures differed: per-ligand mean scores were {f3(_c.mean_swap)} kcal/mol for native NDP structures (4CV1, 4CV0) and {f3(_c.mean_native)} kcal/mol for native NAP structures (4D44, 4ALK, 6YUR, 4ALI), with median difference {f3(_c.median_diff)} kcal/mol (Wilcoxon p = {fpv(_c.p)}). Because the same-backbone swap changes nothing, this native difference is attributable to the protein conformation and the co-crystallized ligand context of the structures, not to the cofactor redox state. Cofactor presence, through steric exclusion and the binding-site geometry, accounts for the R+ results reported above; distinguishing NADP⁺ from NADPH would require a scoring approach that represents cofactor charge or electronic state.", align="justify")

heading(doc, "3.8 Censoring-Aware Benchmark on All 184 Compounds", 2)
_g = M2("n184_all", "CoxGB_D"); _gc = M2("n184_all", "CoxGB_C"); _pe = M2("n184_all", "pEnz")
_c1 = C2("n184_all", "CoxGB D vs raw R+ 4CV0"); _c2 = C2("n184_all", "CoxGB D vs harmonic consensus")
_c3 = C2("n184_all", "D vs C (CoxGB)"); _c4 = C2("n134_exact", "D vs C (CoxGB)"); _c5 = C2("n184_all", "CoxGB D vs pEnz")
para(doc, f"Recovering the 50 censored compounds gave {D['aud2']['n_total']} compounds, {D['aud2']['scaffolds_184']} scaffolds, and {int(_g.n_comparable_pairs):,} comparable pairs (Figure 6B, Table 5, Tables S16 and S17). CoxGB D reached a censoring-aware C-index of {cci(_g)} and ROC-AUC of {aci(_g)} for MIC ≤ 8 µg/mL, with Spearman ρ = {f3(_g.spearman_vs_observed_pMIC_exact_subset, True)} against observed pMIC on the exact-MIC subset. CoxGB C reached C-index {cci(_gc)} and ROC-AUC {aci(_gc)}. CoxGB D exceeded the raw R+ 4CV0 Vina score (C-index {cci(M2('n184_all','raw_Rplus_4CV0'))}; ΔC = {f3(_c1.delta_c, True)} {dci(_c1)}, p = {fpv(_c1.p_dc)}; ΔAUC = {f3(_c1.delta_auc, True)} {dai(_c1)}, p = {fpv(_c1.p_da)}) and the unfitted harmonic-rank consensus (C-index {cci(M2('n184_all','harmonic_rank_consensus'))}; ΔC = {f3(_c2.delta_c, True)} {dci(_c2)}, p = {fpv(_c2.p_dc)}; ΔAUC = {f3(_c2.delta_auc, True)} {dai(_c2)}, p = {fpv(_c2.p_da)}). The incremental value of docking features remained small: CoxGB D versus CoxGB C gave ΔC = {f3(_c3.delta_c, True)} {dci(_c3)}, p = {fpv(_c3.p_dc)}, and ΔAUC = {f3(_c3.delta_auc, True)} {dai(_c3)}, p = {fpv(_c3.p_da)}. On the exact-MIC subset, the same comparison gave ΔAUC = {f3(_c4.delta_auc, True)} {dai(_c4)}, p = {fpv(_c4.p_da)}. The linear models were weaker: Tobit D reached C-index {cci(M2('n184_all','Tobit_D'))} and ROC-AUC {aci(M2('n184_all','Tobit_D'))}, and CoxPH D reached C-index {cci(M2('n184_all','CoxPH_D'))} and ROC-AUC {aci(M2('n184_all','CoxPH_D'))}. Measured pEnz remained the ceiling (C-index {cci(_pe)}; ROC-AUC {aci(_pe)}); CoxGB D versus pEnz gave ΔC = {f3(_c5.delta_c, True)}, p = {fpv(_c5.p_dc)}. The censored analysis therefore supports a nonlinear descriptor-based ranking of whole-cell activity, with a modest and mostly non-significant contribution from docking features, and it does not displace measured enzyme potency.", align="justify")

heading(doc, "3.9 ΔScore_cof as a Cofactor-Overlap Detector", 2)
_o = DT("pose_pair_1134", "overlap_lt2A_Rminus"); _r = DT("pose_pair_1134", "rank_inflation"); _b = DT("compound_189_boltzmann", "rank_inflation_boltzmann")
_alk = DT("pose_pair_4ALK", "overlap_lt2A_Rminus"); _d44 = DT("pose_pair_4D44", "overlap_lt2A_Rminus")
_g25 = E3("GDL25"); _g22 = E3("GDL22"); _chl = E3("Chloramphenicol")
para(doc, f"Across {int(_o.n):,} pose pairs, ΔScore_cof detected R− overlap with reference cofactor coordinates below 2.0 Å with ROC-AUC {auci(_o)} (4ALK {auci(_alk)}; 4D44 {auci(_d44)}) (Figure 6C, Table 5, Table S18). The overlap label was positive for {int(_o.n_positive):,}/{int(_o.n):,} pose pairs. At ΔScore_cof ≥ +1.0, +1.5, and +2.0 kcal/mol, specificity was {_o['spec_at_1.0']*100:.0f}%, {_o['spec_at_1.5']*100:.0f}%, and {_o['spec_at_2.0']*100:.0f}% and positive predictive value was {_o['ppv_at_1.0']*100:.0f}%, {_o['ppv_at_1.5']*100:.0f}%, and {_o['ppv_at_2.0']*100:.0f}%, with sensitivities of {_o['sens_at_1.0']*100:.1f}%, {_o['sens_at_1.5']*100:.1f}%, and {_o['sens_at_2.0']*100:.1f}%. For rank inflation, ROC-AUC was {auci(_r)} per pose pair ({int(_r.n_positive)} flagged pose pairs) and {auci(_b)} for Boltzmann-weighted compound scores ({int(_b.n_positive)} of {int(_b.n)} compounds). Among the external compounds, hecogenin acetate (GDL25) moved from Boltzmann rank #{int(_g25.rank_boltzmann_Rminus)}/189 in R− ({f2(_g25.boltzmann_Rminus)} kcal/mol) to #{int(_g25.rank_boltzmann_Rplus)}/189 in R+ ({f2(_g25.boltzmann_Rplus)} kcal/mol), with ΔScore_cof = {f2(_g25.delta_score_cof_boltzmann, True)} kcal/mol (Boltzmann) and {f2(_g25.delta_score_cof_mean, True)} kcal/mol (mean), and met the rank-inflation flag. Botogenin (GDL22) moved from #{int(_g22.rank_boltzmann_Rminus)}/189 ({f2(_g22.boltzmann_Rminus)} kcal/mol) to #{int(_g22.rank_boltzmann_Rplus)}/189 ({f2(_g22.boltzmann_Rplus)} kcal/mol), with ΔScore_cof = {f2(_g22.delta_score_cof_boltzmann, True)} and {f2(_g22.delta_score_cof_mean, True)} kcal/mol; its R+ Boltzmann rank of #{int(_g22.rank_boltzmann_Rplus)} is not in the bottom 50%, so it did not meet the formal rank-inflation flag. Chloramphenicol showed no such shift (ΔScore_cof = {f2(_chl.delta_score_cof_boltzmann, True)} kcal/mol Boltzmann; {f2(_chl.delta_score_cof_mean, True)} kcal/mol mean). All five external compounds overlapped the reference cofactor coordinates in 6/6 R− structures, so overlap alone does not separate them; the score difference does. ΔScore_cof is a diagnostic of pose placement, not a binding free energy.", align="justify")

caption(doc, "Table 5.", "Summary of the three extensions. C-index and ROC-AUC intervals are 5,000 scaffold-cluster bootstrap 95% confidence intervals.")
_rows = [
 ["1. Opposite-redox swap", f"Same backbone, NAP ↔ NDP, {len(D['maps'])} Vina maps", f"{int(D['maps'].n_grid_points_differ.sum())} differing grid points; max |Δ| = {D['maps'].max_abs_diff.max():.1f}"],
 ["", f"Same backbone, {_s['n_pairs']:,} pose pairs", f"{_s['n_score_identical']:,}/{_s['n_pairs']:,} identical; max |ΔScore| = {_s['max_abs_score_diff']:.3f} kcal/mol; ρ = {D['pool'].spearman_native_vs_swap:.4f}"],
 ["", "Native NDP (4CV1, 4CV0) vs native NAP (4D44, 4ALK, 6YUR, 4ALI)", f"mean {f3(_c.mean_swap)} vs {f3(_c.mean_native)} kcal/mol; median diff {f3(_c.median_diff)}; Wilcoxon p = {fpv(_c.p)}"],
 ["2. Censored benchmark (n = 184)", "CoxGB D: C-index; ROC-AUC (MIC ≤ 8 µg/mL)", f"{cci(_g)}; {aci(_g)}"],
 ["", "CoxGB D vs raw R+ 4CV0", f"ΔC = {f3(_c1.delta_c, True)}, p = {fpv(_c1.p_dc)}; ΔAUC = {f3(_c1.delta_auc, True)}, p = {fpv(_c1.p_da)}"],
 ["", "CoxGB D vs harmonic-rank consensus", f"ΔC = {f3(_c2.delta_c, True)}, p = {fpv(_c2.p_dc)}; ΔAUC = {f3(_c2.delta_auc, True)}, p = {fpv(_c2.p_da)}"],
 ["", "CoxGB D vs CoxGB C", f"ΔC = {f3(_c3.delta_c, True)}, p = {fpv(_c3.p_dc)}; ΔAUC = {f3(_c3.delta_auc, True)}, p = {fpv(_c3.p_da)}"],
 ["", "pEnz (ceiling): C-index; ROC-AUC", f"{cci(_pe)}; {aci(_pe)}"],
 ["3. ΔScore_cof detector", f"Overlap < 2.0 Å, {int(_o.n):,} pose pairs", f"ROC-AUC {auci(_o)}; specificity {_o['spec_at_1.0']*100:.0f}% and PPV {_o['ppv_at_1.0']*100:.0f}% at ≥ +1.0 kcal/mol"],
 ["", "Rank inflation, pose pairs; Boltzmann compounds", f"ROC-AUC {auci(_r)}; {auci(_b)}"],
 ["", "External compounds, Boltzmann rank R− → R+", f"GDL25 #{int(_g25.rank_boltzmann_Rminus)} → #{int(_g25.rank_boltzmann_Rplus)}; GDL22 #{int(_g22.rank_boltzmann_Rminus)} → #{int(_g22.rank_boltzmann_Rplus)}; chloramphenicol #{int(_chl.rank_boltzmann_Rminus)} → #{int(_chl.rank_boltzmann_Rplus)}"],
]
table(doc, ["Extension", "Comparison", "Result"], _rows, size=7.5, widths=[1.5, 2.4, 2.6])
picture(doc, "/workspace/abr-fabi-q1/jcim_submission/figures_jcim/Figure6_Novelty_Extensions.png", 6.5)
caption(doc, "Figure 6.", f"Novelty extensions. (A) Opposite-redox swap: distribution of swapped − native Vina score differences for {D['sum1']['n_pairs']:,} pose pairs on the same backbones, and per-ligand mean native R+ scores of native NDP and native NAP structures (scores above +1 kcal/mol are drawn at +1). (B) Censoring-aware C-index and ROC-AUC (MIC ≤ 8 µg/mL) on all 184 compounds with scaffold-cluster bootstrap 95% confidence intervals; dotted lines mark 0.5. (C) ROC curves of ΔScore_cof for overlap with reference cofactor coordinates and for rank inflation, and Boltzmann-rank changes of the five external compounds between R− and R+; the table lists Boltzmann and mean ΔScore_cof (kcal/mol).")

heading(doc, "3.10 Limitations", 2)
para(doc, "Six crystal structures do not cover all FabI conformations, and Vina treats the receptor and cofactor as rigid. Screening exhaustiveness 4 may undersample flexible ligands; the stratified exhaustiveness check is reported above. The benchmark contains 53 scaffolds and is narrower than natural-product chemical space. Out-of-fold R² values were negative for the descriptor and docking models of pMIC and ΔpActivity, so these models are ranking diagnostics rather than calibrated MIC predictors. Scaffold-cluster intervals do not include refitting uncertainty, and best-estimator selection used the same held-out predictions. Inner penalty selection was not scaffold-grouped. Protonation and the rule-based ionization proxy were not independently verified against experimental pKa values. No uptake or efflux measurements were made. No cell-free FabI IC₅₀ values are available for the external natural products, and no independent prospective dataset or wet-lab validation was performed. The redox-swap result shows that Vina scores are insensitive to the cofactor redox state, not that the redox state is biologically irrelevant. In the censored benchmark, the four MIC left-censored compounds enter the Cox models as events at their bound, the C-index and ROC-AUC were computed from out-of-fold predictions of models selected within the same scaffold splits, and the gain of CoxGB D over CoxGB C was not significant on n = 184. The overlap label used to evaluate ΔScore_cof is highly prevalent (98.3% of pose pairs), so high specificity at positive thresholds coexists with modest sensitivity, and the detector has not been tested on another target.", align="justify")

heading(doc, "4. Conclusions", 1)
para(doc, f"Retaining the crystallographic cofactor is required for native-pose recovery in this matched //S. aureus// FabI docking comparison: R+ receptors recovered the crystal pose at rank 1 in 6/6 structures, whereas R− receptors did so in 0/6, and overlap with reference cofactor coordinates was {ph:.1f}% versus {pa:.1f}%. Under scaffold-split evaluation, docking features did not reliably improve whole-cell pMIC beyond descriptors or simple docking baselines (D versus C ExtraTrees Δρ = {sg(dc_p.delta_rho)}, p = {dc_p.p:.2f}). For ΔpActivity, Model D Ridge showed a suggestive enrichment signal that depended on the estimator and reversed under the IC₅₀-only enzyme endpoint. The structural comparison is the robust result; the whole-cell prediction gains are limited and should not be generalized to other targets without independent testing. The opposite-redox swap showed that Vina is blind to the NADP⁺/NADPH state on identical backbones, so the difference between native NDP and native NAP structures reflects protein conformation. Censoring-aware modeling of all 184 compounds ranked whole-cell activity with CoxGB D at ROC-AUC 0.806, significantly above raw docking baselines but not significantly above descriptor-only CoxGB C, and below measured pEnz. ΔScore_cof provides a simple, open-source check (cofactor-audit) for poses whose R− scores are inflated by overlap with the cofactor site.", align="justify")

heading(doc, "Data and Software Availability", 1)
para(doc, "Bioactivity data were obtained from ChEMBL target CHEMBL3994 [11]. The local extracts are dated 23 December 2026, and the original download logs do not record the ChEMBL release identifier. Crystal structures 4D44, 4ALK, 4CV1, 6YUR, 4ALI, and 4CV0 were obtained from the RCSB Protein Data Bank [7–10]. External compound data are from Marbán-González et al. [1]. Software versions used in the original docking and modeling runs: AutoDock Vina 1.2.7, Meeko 0.9.0, RDKit 2026.09.3, and Python 3.12; random seed 42. The cleaned receptors, docking poses, Phase 1 revision scripts and outputs, figures, and tables are provided in the accompanying data package, together with the extension scripts and verified outputs for the redox swap (novelty_extensions/redox_swap), the censored benchmark (novelty_extensions/censored_regression), and the ΔScore_cof detector (novelty_extensions/cofactor_detector). The open-source cofactor-audit command-line tool (MIT license; cofactor_audit_cli/) audits receptor PDBQT files for missing, duplicated, or stray cofactor copies, measures pose overlap with reference cofactor coordinates, and computes ΔScore_cof and rank collapse between R+ and R− scores; all 13 unit tests passed. [GitHub repository URL and Zenodo archival DOI to be inserted upon final release]", align="justify")

heading(doc, "Supporting Information", 1)
para(doc, "Supporting Information: receptor audit; all 40 scaffold-split model rows; scaffold-cluster bootstrap comparisons; prevalence-matched BEDROC₂₀ nulls; endpoint, record, and mass sensitivity; leave-one-document-out results; exhaustiveness sensitivity; redocking rank breakdown; L2V construct audit; pose-count audit; external-compound profiles; the JCIM reproducibility checklist; and tables for the opposite-redox swap, the 184-compound censored benchmark, the ΔScore_cof detector, and the cofactor-audit tool.", align="justify")

heading(doc, "Author Information", 1)
para(doc, "**Corresponding Author**", size=11)
para(doc, "Sathish Kumar Kamaraj — Professor Titular C (Senior grade), Centro de Investigación en Ciencia Aplicada y Tecnología Avanzada (CICATA), Unidad Altamira, Instituto Politécnico Nacional (IPN), Altamira, Tamaulipas 89600, Mexico; ORCID: 0000-0001-5145-6962; E-mail: skamaraj@ipn.mx", size=10)
para(doc, "**Notes**", size=11)
para(doc, "The author declares no competing financial interest.", size=10)
heading(doc, "Acknowledgments", 1)
para(doc, "The author thanks the Instituto Politécnico Nacional (IPN) and CICATA Unidad Altamira for institutional support.", align="justify")

heading(doc, "References", 1)
refs = [l.rstrip("\n") for l in open("/workspace/abr-fabi-jcim-build/refs.txt") if l.strip()]
refs[0] = "[1] Marbán-González, Alberto; Varela-Jiménez, Jesús Elías; Cruz-Martínez, Yesica R.; Pérez-Valera, Olivia; Delgado, Guillermo; Delgado, Tzasna Hernández; Nolasco-Quintana, Ninfa Yaret; Alvarez, Laura; Medina-Franco, José L. (2026). Computational and Experimental Testing of Natural Products Against Staphylococcus aureus. ACS Omega. https://doi.org/10.1021/acsomega.6c06382"
refs += [
 "[16] Tobin, James (1958). Estimation of Relationships for Limited Dependent Variables. Econometrica 26(1), 24. https://doi.org/10.2307/1907382",
 "[17] Cox, D. R. (1972). Regression Models and Life-Tables. Journal of the Royal Statistical Society Series B: Statistical Methodology 34(2), 187-202. https://doi.org/10.1111/j.2517-6161.1972.tb00899.x",
 "[18] Pölsterl, Sebastian (2020). scikit-survival: A Library for Time-to-Event Analysis Built on Top of scikit-learn. J. Mach. Learn. Res. 21(212), 1-6.",
]
for rf in refs:
    para(doc, rf, size=9, space_after=2)

doc.save(OUT)
print("saved", OUT, "exhaustiveness", exh is not None)
print("endpoint counts", n_ic50, n_both, n_ki, "pmic diffs", n_diff, float(diff.max()))
