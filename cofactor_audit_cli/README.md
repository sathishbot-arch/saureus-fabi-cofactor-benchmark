# cofactor-audit

Lightweight quality control for docking against cofactor-dependent enzymes (for example NADP(H)-dependent reductases such as *S. aureus* FabI).

It catches three problems that silently corrupt docking campaigns:

1. **Receptor preparation errors**: a catalytic cofactor missing from a holo receptor, duplicated cofactor copies, or stray `UNL` residues left by ligand/cofactor conversion.
2. **Cofactor-cleft overlap**: docked poses that occupy the crystallographic coordinates of a cofactor that is absent from the receptor.
3. **Score inflation when the cofactor is removed**: `DeltaScore_cof = Score(R+) - Score(R-)`, where R+ is the cofactor-retained receptor and R- the cofactor-removed receptor. Positive values mean the ligand scored more favourably without the cofactor.

Only NumPy is required.

## Install

```bash
pip install -e . --no-build-isolation
```

## Commands

### 1. receptor

```bash
cofactor-audit receptor receptor.pdbqt [more files, directories or globs] \
    --cofactor NAP,NDP,FAD,NAD [--expected-copies 1] [--expected-heavy 48] \
    [--json report.json] [--csv report.csv] [--strict]
```

Reports total atoms, protein atoms, number of cofactor instances (residue name + chain + residue number), cofactor heavy-atom and total atom counts, and UNL atom counts. Flags: `COFACTOR_MISSING`, `COFACTOR_DUPLICATED`, `COFACTOR_COPY_COUNT_LOW`, `STRAY_UNL`, `COFACTOR_HEAVY_COUNT_<n>_EXPECTED_<m>`. `--strict` exits with code 1 if any file is flagged.

### 2. poses

```bash
cofactor-audit poses poses_dir --cofactor-ref cofactor.pdb [--cutoff 2.0] [--cofactor NAP,NDP] \
    [--json report.json] [--csv report.csv]
```

For every pose file (first MODEL only), computes the minimum heavy-atom distance to the reference cofactor heavy atoms and flags poses below `--cutoff` (default 2.0 A). The reference may be a PDB or PDBQT cofactor file; HETATM records are used when no `--cofactor` filter is given.

### 3. delta-score

```bash
cofactor-audit delta-score --rplus scores_Rplus.csv --rminus scores_Rminus.csv [--threshold 1.5] \
    [--id-cols ligand_id,pdb_id] [--score-col vina_aff] [--json report.json] [--csv report.csv]
```

Matches rows on the id columns, computes `DeltaScore_cof`, within-receptor ranks (rank 1 = best score) and rank collapse (`rank_Rplus - rank_Rminus`). A row is flagged when `DeltaScore_cof >= threshold` or when it shows rank inflation (top 20% in R- but bottom 50% in R+).

## Interpretation notes

* `DeltaScore_cof` is a diagnostic of receptor preparation and pose placement, not a binding free energy.
* AutoDock Vina scores are in kcal/mol but are empirical scores; differences should be described as score differences.
* A large positive `DeltaScore_cof` can also arise from steric clashes in R+ for very large ligands; inspect the pose geometry (`poses` subcommand) before calling a compound a cofactor-cleft false positive.

## Tests

```bash
python -m pytest -q
```

## License

MIT
