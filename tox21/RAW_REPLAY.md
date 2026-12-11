# Rebuild both Tox21 adjudications

This command starts with the PubChem dose-response exports and rebuilds the 4,428-candidate registry, the initial and corrected candidate labels, and the paired evaluations. It uses the released, frozen prediction table by default. Use `--predictions` to supply a new model fit whose prediction file matches the historical SHA-256.

## Inputs and environment

Restore the seven files listed in [`raw_inputs.csv`](raw_inputs.csv) beneath the directory passed to `--inputs`. This includes the official assay tables and assay descriptions for CYP2C9 AID 1671198 and the luciferase counterscreen AID 1224835, plus three prepared structure tables used to exclude prior candidates. The upstream URLs identify the source of each table. For the prepared exclusion tables, the URLs point to upstream datasets. Use the exact prepared tables with the recorded hashes. Current exports from a mutable endpoint may differ from the historical snapshots.

Use the tested 64-bit Windows and Python 3.12 environment for exact-byte verification. The historical hashes include Windows line endings in generated CSV and JSON files. Install the following packages:

```sh
python -m pip install numpy==1.26.4 pandas==2.3.3 rdkit==2026.3.3
```

Use a new output directory:

```sh
python tox21/rebuild_raw.py --inputs ./restored-inputs --work ./tox21-raw-rebuild
```

The command checks input SHA-256 before running. It stages the historical protocol and the public prediction lock in the work directory, then runs the repository's registry builder and both historical adjudicators and evaluators. The working copy receives the two label tables, quality-control counts, summaries, and all evaluation CSVs. The repository files are read-only during this run.

The registry, both candidate-level label tables, both assay QC records and ten evaluation CSVs match the historical artifact hashes in the verified environment. Each evaluation includes three label rules, five seeds, four budgets, 540 shortlist cells, and 1,200 paired comparisons. Evaluation timestamps are excluded from the summary comparison. The initial and corrected results are two adjudications of the same retrospective assay panel. The corrected decoder accepts a mismatched 15-position all-zero exclusion mask as excluding no dose and evaluates the visible numeric dose window.

The validation command uses an existing prediction table. The repository's separate training workflow is the entry point for computing new scores. Upstream data and model terms apply to their respective inputs.
