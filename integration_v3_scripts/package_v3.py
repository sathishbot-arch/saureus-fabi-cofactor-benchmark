import os, shutil, zipfile, hashlib
B = "/workspace/abr-fabi-q1"
J = B + "/jcim_submission"
OLD = B + "/jcim_submission_v2_backup/ABR_FabI_JCIM_Data_Package.zip"
STAGE_ROOT = B + "/integration_v3/pkg"
STAGE = STAGE_ROOT + "/ABR_FabI_JCIM_Data_Package"
shutil.rmtree(STAGE_ROOT, ignore_errors=True)
os.makedirs(STAGE_ROOT)
with zipfile.ZipFile(OLD) as z:
    z.extractall(STAGE_ROOT)
assert os.path.isdir(STAGE)

# updated figures (Figures 1-5 unchanged; add Figure 6 and keep Canva GA)
for f in os.listdir(J + "/figures_jcim"):
    shutil.copy2(os.path.join(J, "figures_jcim", f), os.path.join(STAGE, "figures_jcim", f))
shutil.copy2(J + "/ABR_FabI_JCIM_Graphical_Abstract_Canva.png", STAGE + "/figures_jcim/ABR_FabI_JCIM_Graphical_Abstract_Canva.png")
shutil.copy2(J + "/ABR_FabI_JCIM_Graphical_Abstract_Canva.pdf", STAGE + "/figures_jcim/ABR_FabI_JCIM_Graphical_Abstract_Canva.pdf")

IGN = shutil.ignore_patterns("__pycache__", ".pytest_cache", "*.pyc")
NXS = STAGE + "/novelty_extensions"
os.makedirs(NXS)
for d in ["redox_swap", "receptors_redox_swap", "censored_regression", "cofactor_detector"]:
    shutil.copytree(f"{B}/novelty_extensions/{d}", f"{NXS}/{d}", ignore=IGN)
shutil.copytree(f"{B}/cofactor_audit_cli", STAGE + "/cofactor_audit_cli", ignore=IGN)

# consistency: no buggy inverted C-index file anywhere
import glob
for p in glob.glob(STAGE + "/**/censored_cv_metrics*.csv", recursive=True):
    txt = open(p).read()
    assert "0.2774" not in txt and "0.1775" not in txt, p
assert open(NXS + "/censored_regression/censored_cv_metrics.csv").read() == open(NXS + "/censored_regression/censored_cv_metrics_verified.csv").read()

# builder scripts for the v3 documents and Figure 6
os.makedirs(STAGE + "/integration_v3_scripts", exist_ok=True)
for f in ["manuscript_v3.py", "si_v3.py", "cover_v3.py", "fig6.py", "ext_common.py", "package_v3.py"]:
    shutil.copy2(f"{B}/integration_v3/scripts/{f}", f"{STAGE}/integration_v3_scripts/{f}")

readme = open(STAGE + "/README.txt").read()
readme = readme.replace("figures_jcim/                          Revised Figures 1-5, matplotlib TOC graphic, and Canva graphical abstract.",
                        "figures_jcim/                          Revised Figures 1-6, matplotlib TOC graphic, and Canva graphical abstract.")
readme += """
novelty_extensions/redox_swap/          Extension 1: opposite-redox cofactor swap (NAP <-> NDP) on identical R+ backbones; Vina map comparison, redocking, 1,134-pose screen, paired comparisons.
novelty_extensions/receptors_redox_swap/ Extension 1: redox-swapped R+ receptor files and receptor audit.
novelty_extensions/censored_regression/ Extension 2: censoring-aware modeling of all 184 paired compounds. Use censored_cv_metrics_verified.csv and censored_paired_comparisons_verified.csv (higher C-index = better concordance). censored_cv_metrics.csv is identical to the verified file; 02_censored_modeling.py has the concordance sign corrected.
novelty_extensions/cofactor_detector/   Extension 3: DeltaScore_cof = Score(R+) - Score(R-) detector performance, per-PDB summary, external compounds, and CLI run outputs.
cofactor_audit_cli/                     Extension 3: open-source MIT-licensed cofactor-audit command-line tool (receptor, poses, delta-score) with unit tests.
integration_v3_scripts/                 Scripts that added the three extensions to the manuscript, Supporting Information, cover letter, Figure 6, and this package.
"""
open(STAGE + "/README.txt", "w").write(readme)

zp = J + "/ABR_FabI_JCIM_Data_Package.zip"
if os.path.exists(zp):
    os.remove(zp)
n = 0
with zipfile.ZipFile(zp, "w", zipfile.ZIP_DEFLATED) as z:
    for root, _, files in os.walk(STAGE):
        for f in sorted(files):
            s = os.path.join(root, f)
            z.write(s, os.path.relpath(s, STAGE_ROOT))
            n += 1
print("files", n, "zip bytes", os.path.getsize(zp))
