import sys, json
sys.path.insert(0, "/workspace/abr-fabi-q1/revision_phase2/scripts")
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

heading(doc, "3.7 Limitations", 2)
para(doc, "Six crystal structures do not cover all FabI conformations, and Vina treats the receptor and cofactor as rigid. Screening exhaustiveness 4 may undersample flexible ligands; the stratified exhaustiveness check is reported above. The benchmark contains 53 scaffolds and is narrower than natural-product chemical space. Out-of-fold R² values were negative for the descriptor and docking models of pMIC and ΔpActivity, so these models are ranking diagnostics rather than calibrated MIC predictors. Scaffold-cluster intervals do not include refitting uncertainty, and best-estimator selection used the same held-out predictions. Inner penalty selection was not scaffold-grouped. Protonation and the rule-based ionization proxy were not independently verified against experimental pKa values. No uptake or efflux measurements were made. No cell-free FabI IC₅₀ values are available for the external natural products, and no independent prospective dataset or wet-lab validation was performed.", align="justify")

heading(doc, "4. Conclusions", 1)
para(doc, f"Retaining the crystallographic cofactor is required for native-pose recovery in this matched //S. aureus// FabI docking comparison: R+ receptors recovered the crystal pose at rank 1 in 6/6 structures, whereas R− receptors did so in 0/6, and overlap with reference cofactor coordinates was {ph:.1f}% versus {pa:.1f}%. Under scaffold-split evaluation, docking features did not reliably improve whole-cell pMIC beyond descriptors or simple docking baselines (D versus C ExtraTrees Δρ = {sg(dc_p.delta_rho)}, p = {dc_p.p:.2f}). For ΔpActivity, Model D Ridge showed a suggestive enrichment signal that depended on the estimator and reversed under the IC₅₀-only enzyme endpoint. The structural comparison is the robust result; the whole-cell prediction gains are limited and should not be generalized to other targets without independent testing.", align="justify")

heading(doc, "Data and Software Availability", 1)
para(doc, "Bioactivity data were obtained from ChEMBL target CHEMBL3994 [11]. The local extracts are dated 23 December 2026, and the original download logs do not record the ChEMBL release identifier. Crystal structures 4D44, 4ALK, 4CV1, 6YUR, 4ALI, and 4CV0 were obtained from the RCSB Protein Data Bank [7–10]. External compound data are from Marbán-González et al. [1]. Software versions used in the original docking and modeling runs: AutoDock Vina 1.2.7, Meeko 0.9.0, RDKit 2026.09.3, and Python 3.12; random seed 42. The cleaned receptors, docking poses, Phase 1 revision scripts and outputs, figures, and tables are provided in the accompanying data package. [GitHub repository URL and Zenodo archival DOI to be inserted upon final release]", align="justify")

heading(doc, "Supporting Information", 1)
para(doc, "Supporting Information: receptor audit; all 40 scaffold-split model rows; scaffold-cluster bootstrap comparisons; prevalence-matched BEDROC₂₀ nulls; endpoint, record, and mass sensitivity; leave-one-document-out results; exhaustiveness sensitivity; redocking rank breakdown; L2V construct audit; pose-count audit; external-compound profiles; and the JCIM reproducibility checklist.", align="justify")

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
for rf in refs:
    para(doc, rf, size=9, space_after=2)

doc.save(OUT)
print("saved", OUT, "exhaustiveness", exh is not None)
print("endpoint counts", n_ic50, n_both, n_ki, "pmic diffs", n_diff, float(diff.max()))
