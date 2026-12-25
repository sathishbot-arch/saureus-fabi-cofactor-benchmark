# S. aureus FabI cofactor-retention benchmark

Reproducible data, scripts, figures, and the `cofactor-audit` command-line tool for the manuscript:

**Cofactor Retention in *Staphylococcus aureus* FabI Docking and Scaffold-Split Benchmarking of Whole-Cell pMIC and ΔpActivity**

Sathish Kumar Kamaraj  
Professor Titular C (Senior grade)  
CICATA Unidad Altamira, Instituto Politécnico Nacional (IPN), Altamira, Tamaulipas 89600, Mexico  
ORCID: [0000-0001-5145-6962](https://orcid.org/0000-0001-5145-6962)  
Email: skamaraj@ipn.mx

This repository is the cleaned JCIM data package. It keeps the verified package layout so the deposited tables, poses, receptors, and scripts stay together. The 240 regenerable AutoDock Vina affinity `.map` files, virtual environments, manuscript `.docx` drafts, and `.zip` archives are not included.

## Key findings

Numbers below are taken from the verified files in this repository and from the manuscript abstract that those files support.

### Gate 1 and Gate 2

- Native-ligand redocking recovered the crystallographic pose at rank 1 in 6/6 cofactor-retained (R+) structures and in 0/6 cofactor-removed (R−) structures. In R− 4D44 and 4ALK the native pose was present at rank 2. Sources: `gate1/cofactor_retained_Rplus/gate1_holo_redocking_validation.csv`, `gate1/cofactor_removed_Rminus/gate1_redocking_validation.csv`.
- Across 1,134 top-ranked poses per state, 98.3% of R− poses and 1.2% of R+ poses overlapped the reference cofactor coordinates; all 14 R+ overlaps came from four compounds heavier than 700 Da.
- The paired ChEMBL enzyme–MIC benchmark contains 184 compounds, of which 134 have exact MIC values (53 Bemis–Murcko scaffolds).
- Under 5-fold scaffold-split cross-validation on the exact MIC subset, the incremental value of docking features for pMIC was negligible: Model D (ExtraTrees) reached ρ = +0.281 (scaffold-cluster 95% CI [−0.025, +0.534]; R² = −0.024), and the paired comparison with descriptor-only Model C gave Δρ = +0.005 (p = 0.95).

### Extension 1 — opposite-redox cofactor swap (NADP⁺ ↔ NADPH)

Source: `novelty_extensions/redox_swap/`.

- Swapping NAP ↔ NDP on the same six R+ backbones left all 120 Vina affinity maps identical (6 receptors × 20 maps; 166,375 grid values each; 0 differing grid points; maximum absolute difference 0.0). See `vina_map_comparison_native_vs_redoxswap.csv`. The raw `.map` files are regenerable and are not stored here.
- All 1,134/1,134 screened pose pairs were score-identical (maximum |ΔScore| = 0.000 kcal/mol) and pose-file-identical. See `redoxswap_screen_summary.json`.
- Native-ligand redocking on the swapped receptors matched the stored clean R+ redocking (6/6). See `redocking_native_vs_redoxswap.csv`.
- The confounded comparison of native NDP structures (4CV1, 4CV0; mean −8.372 kcal/mol) versus native NAP structures (4D44, 4ALK, 6YUR, 4ALI; mean −6.062 kcal/mol) differed (per-ligand means, n = 189; median difference −1.164 kcal/mol; Wilcoxon p = 5.86 × 10⁻²⁷). See `paired_wilcoxon_native_vs_redoxswap.csv`. The same-backbone swap shows that this native gap is a protein-conformation difference, not a cofactor redox-state difference in Vina’s scoring function.

### Extension 2 — censoring-aware modeling of all 184 paired compounds

Sources: `novelty_extensions/censored_regression/censored_cv_metrics_verified.csv` and `censored_paired_comparisons_verified.csv`. Use these verified files. `censored_cv_metrics.csv` is byte-identical to the verified metrics file. `02_censored_modeling.py` is the version with the concordance sign corrected. The earlier inverted-sign backup is not included.

The 184-compound set recovers 50 censored MIC compounds: 46 right-censored (MIC > 20–200 µg/mL) and 4 left-censored (MIC ≤ 0.016–0.063 µg/mL), adding 15 Bemis–Murcko scaffolds (68 scaffolds total). 98/184 compounds are active at MIC ≤ 8 µg/mL. See `censored_audit_summary.json`.

| Predictor (n = 184, 5-fold scaffold CV) | Censoring-aware C-index [95% CI] | ROC-AUC, MIC ≤ 8 µg/mL [95% CI] | Spearman ρ on the exact subset |
|---|---|---|---|
| Raw R+ 4CV0 Vina score | 0.586 [0.496, 0.688] | 0.600 [0.478, 0.742] | +0.123 |
| Unfitted harmonic-rank consensus | 0.599 [0.522, 0.666] | 0.635 [0.533, 0.737] | +0.261 |
| Linear Tobit Model D | 0.606 [0.522, 0.708] | 0.622 [0.497, 0.759] | +0.150 |
| Linear CoxPH Model D | 0.591 [0.518, 0.661] | 0.614 [0.498, 0.732] | +0.318 |
| Nonlinear CoxGB Model C (descriptors) | 0.702 [0.627, 0.774] | 0.770 [0.681, 0.850] | +0.434 |
| Nonlinear CoxGB Model D (docking + descriptors) | 0.723 [0.659, 0.783] | 0.806 [0.736, 0.876] | +0.507 |
| Experimental pEnz | 0.823 [0.780, 0.861] | 0.910 [0.862, 0.956] | +0.720 |

Paired scaffold-cluster comparisons on n = 184:

- CoxGB D vs raw R+ 4CV0: ΔC = +0.137, p = 0.0032; ΔAUC = +0.206, p = 0.0036.
- CoxGB D vs unfitted harmonic-rank consensus: ΔC = +0.124, p = 0.0008; ΔAUC = +0.172, p = 0.0020.
- CoxGB D vs CoxGB C: ΔC = +0.021, p = 0.47; ΔAUC = +0.036, p = 0.27.
- On the exact subset (n = 134), CoxGB D vs CoxGB C gave ΔAUC = +0.057 [+0.002, +0.103], p = 0.0436.
- Experimental pEnz remained above CoxGB D on n = 184 (CoxGB D vs pEnz: ΔC = −0.100, p = 0.0008).

### Extension 3 — ΔScore_cof detector and cofactor-audit CLI

Source: `novelty_extensions/cofactor_detector/delta_score_cof_detection_performance.csv`.

ΔScore_cof = Score(R+) − Score(R−).

- Detection of R− overlap with reference cofactor coordinates below 2.0 Å, across 1,134 pose pairs: ROC-AUC = 0.935 [0.909, 0.981]. Per receptor, 4ALK = 0.995 and 4D44 = 0.989. At ΔScore_cof ≥ +1.0, +1.5, and +2.0 kcal/mol, specificity and positive predictive value for this overlap label were 1.0.
- Rank-inflation detection: ROC-AUC = 0.902 [0.850, 0.949] per pose pair, and 0.953 [0.881, 0.993] for Boltzmann-weighted compound scores.
- External ACS Omega 2026 compounds (`external5_delta_score_cof_compound.csv`): Hecogenin acetate (GDL25) moved from Boltzmann rank 2/189 in R− to 173/189 in R+, ΔScore_cof = +3.893 kcal/mol, and is flagged for rank inflation. Botogenin (GDL22) moved from rank 1/189 to 40/189, ΔScore_cof = +2.726 kcal/mol, but is not flagged by the formal rank-inflation rule (top 20% in R− and bottom 50% in R+). Chloramphenicol showed ΔScore_cof = −0.984 kcal/mol and was not flagged.

## Repository structure

```
README.md
README.txt                         Original data-package note
LICENSE                            MIT License
CITATION.cff
.gitignore
cofactor_audit_cli/                Installable cofactor-audit package and tests
receptors/
  cofactor_removed_Rminus/         Cofactor-removed (R−) receptors
  cofactor_retained_Rplus/         Cofactor-retained (R+) receptors
novelty_extensions/
  receptors_redox_swap/            Opposite-redox swapped R+ receptors
  redox_swap/                      Extension 1 scripts, redocking poses, and tables
  censored_regression/             Extension 2 scripts and verified tables
  cofactor_detector/               Extension 3 detector tables and CLI run outputs
data/                              ChEMBL CHEMBL3994 extracts, RCSB metadata, external compounds
gate1/                             Gate 1 docking and redocking outputs
gate2/                             Gate 2 scaffold-split modeling outputs
revision_phase1/                   Phase 1 sensitivity, LODO, exhaustiveness, and related outputs
revision_phase2_scripts/           Scripts used to rebuild revised figures and documents
integration_v3_scripts/            Scripts that integrated Extensions 1–3
scripts/original_analysis/         Original Gate 1 / Gate 2 analysis scripts
ligands/                           Prepared ligand files
poses/
  cofactor_removed_Rminus/         1,140 PDBQT files
  cofactor_retained_Rplus/         1,140 PDBQT files
figures_jcim/                      Figures 1–6 (PNG and PDF), TOC graphic, Canva graphical abstract
tables_jcim/                       Revised manuscript and Supporting Information tables
```

Some historical receptor filenames still end in `_receptor_holo` even when the cofactor was removed. The directory names `cofactor_removed_Rminus` and `cofactor_retained_Rplus` are the authoritative labels.

Many analysis scripts retain absolute paths from the original analysis machine (`/workspace/abr-fabi-q1/`). They are deposited unchanged as the verified analysis record. The tables and pose files they produced are included, so the reported numbers can be checked without rerunning those paths.

## cofactor-audit CLI

```bash
cd cofactor_audit_cli
pip install -e . --no-build-isolation
python -m pytest -q
```

The test suite contains 13 tests. Commands:

```bash
cofactor-audit receptor receptor.pdbqt --cofactor NAP,NDP --expected-copies 1
cofactor-audit poses poses_dir --cofactor-ref cofactor.pdb --cutoff 2.0
cofactor-audit delta-score --rplus scores_Rplus.csv --rminus scores_Rminus.csv --threshold 1.5
```

See `cofactor_audit_cli/README.md` for the full options.

## Software

AutoDock Vina 1.2.7, Meeko 0.9.0, RDKit 2026.09.3, and Python 3.12; random seed 42.

## License

MIT License. Copyright (c) 2026 Sathish Kumar Kamaraj. See `LICENSE`.

## Citation

See `CITATION.cff`. A Zenodo DOI has not been minted yet. The manuscript Data and Software Availability statement still has a placeholder for the GitHub repository URL and the Zenodo DOI.

## Data sources

Bioactivity data: ChEMBL target CHEMBL3994. Crystal structures 4D44, 4ALK, 4CV1, 6YUR, 4ALI, and 4CV0: RCSB Protein Data Bank. External compounds: Marbán-González et al., ACS Omega (2026).
