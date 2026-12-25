import sys
sys.path.insert(0, "/workspace/abr-fabi-q1/revision_phase2/scripts")
sys.path.insert(0, "/workspace/abr-fabi-q1/integration_v3/scripts")
from ext_common import *
from docx_helpers import *
import pandas as pd
from docx import Document

B = "/workspace/abr-fabi-q1"
P1 = B + "/revision_phase1/results"
OUT = B + "/jcim_submission/ABR_FabI_JCIM_Cover_Letter.docx"
cb = pd.read_csv(f"{P1}/cluster_bootstrap_all_models.csv")
pc = pd.read_csv(f"{P1}/paired_cluster_bootstrap_comparisons.csv")
def M(t, p): return cb[(cb.target == t) & (cb.predictor == p)].iloc[0]
def C(prefix): return pc[pc.comparison.str.startswith(prefix)].iloc[0]
dET = M("pMIC", "D_ExtraTrees"); harm = M("pMIC", "baseline_harmonic_consensus"); dR = M("delta_pActivity", "D_Ridge")
dc = C("pMIC D vs C, same estimator (ExtraTrees)")
dd = C("delta_pActivity D vs C, same estimator (Ridge)")
db = C("delta_pActivity D (Ridge) vs C (ExtraT")
def sg(x): return f3(float(x), True)

doc = Document()
setup(doc, margin=1.0)
para(doc, "Sathish Kumar Kamaraj", bold=True, size=12, space_after=0)
para(doc, "Professor Titular C (Senior grade)", size=11, space_after=0)
para(doc, "Centro de Investigación en Ciencia Aplicada y Tecnología Avanzada (CICATA), Unidad Altamira, Instituto Politécnico Nacional (IPN)", size=10, space_after=0)
para(doc, "Km 14.5 Carretera Tampico–Puerto Industrial Altamira, Altamira, Tamaulipas 89600, Mexico", size=10, space_after=0)
para(doc, "E-mail: skamaraj@ipn.mx | ORCID: 0000-0001-5145-6962", size=10, space_after=10)
para(doc, "24 December 2026", size=11, space_after=8)
para(doc, "Editor-in-Chief", size=11, space_after=0)
para(doc, "Journal of Chemical Information and Modeling", size=11, space_after=8)
para(doc, "Dear Editor,", size=11)
para(doc, "Please consider the manuscript entitled “Cofactor Retention in Staphylococcus aureus FabI Docking and Scaffold-Split Benchmarking of Whole-Cell pMIC and ΔpActivity” for publication as an Article in the Journal of Chemical Information and Modeling.", align="justify")
para(doc, "The study compares cofactor-removed (R−) and cofactor-retained (R+) receptors prepared from the same six inhibitor-bound S. aureus FabI crystal structures, and then benchmarks structure- and descriptor-guided models of whole-cell pMIC and of ΔpActivity under Bemis–Murcko scaffold splits. The structural result is clear: native-ligand redocking recovered the crystallographic pose at rank 1 in 6/6 cofactor-retained structures and in 0/6 cofactor-removed structures, and overlap with the reference cofactor coordinates was 1.2% versus 98.3% of 1,134 top-ranked poses.", align="justify")
para(doc, f"The whole-cell benchmark is reported conservatively. For pMIC, Model D ExtraTrees reached ρ = {sg(dET.rho)}, but the same-estimator comparison with descriptor-only Model C was Δρ = {sg(dc.delta_rho)} (scaffold-cluster p = {dc.p:.2f}). The unfitted harmonic-rank consensus reached ρ = {sg(harm.rho)}. For ΔpActivity, Model D Ridge reached ρ = {sg(dR.rho)}, R² = {sg(dR.R2)}, and ROC-AUC = {dR.AUC:.3f}. The matched Ridge comparison with Model C was Δρ = {sg(dd.delta_rho)} (p = {dd.p:.3f}), whereas the comparison with the best Model C estimator was not significant (Δρ = {sg(db.delta_rho)}, p = {db.p:.2f}). This ΔpActivity signal is therefore described as suggestive and estimator-dependent, and it is sensitive to the IC₅₀-only enzyme endpoint. Access–retention descriptors are treated as a hypothesis, not as measured uptake or efflux. No wet-lab validation or independent prospective dataset is claimed.", align="justify")

_s = D["sum1"]; _c = D["ctx"]; _g = M2("n184_all", "CoxGB_D")
_c1 = C2("n184_all", "CoxGB D vs raw R+ 4CV0"); _c2 = C2("n184_all", "CoxGB D vs harmonic consensus"); _c3 = C2("n184_all", "D vs C (CoxGB)")
_o = DT("pose_pair_1134", "overlap_lt2A_Rminus"); _b = DT("compound_189_boltzmann", "rank_inflation_boltzmann")
para(doc, f"Three extensions strengthen the mechanistic and practical scope of the manuscript. First, an opposite-redox cofactor swap (NAP ↔ NDP) on the same six R+ backbones left all {len(D['maps'])} Vina affinity maps identical ({int(D['maps'].n_grid_points_differ.sum())} differing grid points) and all {_s['n_score_identical']:,}/{_s['n_pairs']:,} screened poses unchanged (maximum |ΔScore| = {_s['max_abs_score_diff']:.3f} kcal/mol). The difference between native NDP structures (mean {f2(_c.mean_swap)} kcal/mol) and native NAP structures (mean {f2(_c.mean_native)} kcal/mol; Wilcoxon p = {fpv(_c.p)}) therefore reflects protein conformation, and Vina does not distinguish the cofactor redox state. Second, a censoring-aware benchmark of all {D['aud2']['n_total']} paired compounds ({D['aud2']['scaffolds_184']} scaffolds) ranked whole-cell activity with CoxGB Model D at ROC-AUC {aci(_g)} and C-index {cci(_g)}, above the raw R+ 4CV0 Vina score (ΔC = {f3(_c1.delta_c, True)}, p = {fpv(_c1.p_dc)}) and the unfitted harmonic-rank consensus (ΔC = {f3(_c2.delta_c, True)}, p = {fpv(_c2.p_dc)}). The gain over descriptor-only CoxGB C was not significant (ΔC = {f3(_c3.delta_c, True)}, p = {fpv(_c3.p_dc)}), and measured pEnz remained higher. Third, ΔScore_cof = Score(R+) − Score(R−) detected overlap with reference cofactor coordinates below 2.0 Å with ROC-AUC {auci(_o)} and Boltzmann-score rank inflation with ROC-AUC {auci(_b)}, and is released as the open-source, MIT-licensed cofactor-audit command-line tool.", align="justify")
para(doc, "This manuscript is original, has not been published previously, and is not under consideration elsewhere. The author declares no competing financial interest. The cleaned receptors, poses, revision scripts, outputs, extension analyses, and the cofactor-audit tool accompany the submission. A public repository URL and archival DOI will be inserted upon final release.", align="justify")
para(doc, "Thank you for your consideration.", size=11, space_after=10)
para(doc, "Sincerely,", size=11, space_after=10)
para(doc, "Sathish Kumar Kamaraj", bold=True, size=11, space_after=0)
para(doc, "Professor Titular C (Senior grade)", size=11, space_after=0)
para(doc, "Centro de Investigación en Ciencia Aplicada y Tecnología Avanzada (CICATA), Unidad Altamira", size=10, space_after=0)
para(doc, "Instituto Politécnico Nacional (IPN)", size=10, space_after=0)
para(doc, "E-mail: skamaraj@ipn.mx", size=10)
doc.save(OUT)
print("cover", OUT)
