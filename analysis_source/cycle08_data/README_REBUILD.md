# Rebuild NCATS inputs from archived raw records

`rebuild_ncats_inputs.py` reconstructs the NCATS candidate table, replicate table and Octant overlap mapping from the archived AID 1645842 CSV plus the original Octant training and blinded structure CSV files. It does not read prepared tables, fitted predictions or unblinded Octant labels. Run in a separate working copy: preparation and analysis scripts overwrite their derived outputs.

## Inputs

The `--raw` argument is the AID CSV path. The `--output` directory is normally `analysis_source/cycle08_data`; its parent must contain the two Octant files under `cycle05_data`. All three inputs are checked against these SHA256 values before reconstruction.

| File | Source | Expected SHA256 |
|---|---|---|
| `NCATS_AID1645842_CYP2C9.csv` | [PubChem AID 1645842 CSV](https://pubchem.ncbi.nlm.nih.gov/rest/pug/assay/aid/1645842/CSV) | `4769c177d824b05be4c7f2807a548f77f59be548b78fdc6ac473a91e4a851658` |
| `cycle05_data/cyp-challenge-TRAIN_inhibition.csv` | [Fixed OpenADMET revision](https://huggingface.co/datasets/openadmet/cyp-challenge-train-test/resolve/5ab9dd9daee4dd98840ad585455a2b5aa386f5d0/cyp-challenge-TRAIN_inhibition.csv) | `b8f79addd266fb6f9f4c222c5e4e73d926362328b6a8d2841871a54e46bd2278` |
| `cycle05_data/cyp-challenge-TEST-BLINDED.csv` | [Fixed OpenADMET revision](https://huggingface.co/datasets/openadmet/cyp-challenge-train-test/resolve/5ab9dd9daee4dd98840ad585455a2b5aa386f5d0/cyp-challenge-TEST-BLINDED.csv) | `a342f8444a8dcb531ca12f3685293f0bd6c36ae9073f491e44a9bc1cc4b741f9` |

The PubChem URL is a live endpoint; the expected hash identifies the archived file used here, rather than guaranteeing that a future download has identical bytes. These source pointers were retained from the historical acquisition record; the December 2026 reconstruction used the archived files. No new raw data or third-party weights are distributed by this addition.

For the downstream dose-window sensitivity, also restore `cycle08_data/NCATS_AID1645842_description.json` from [PubChem assay description](https://pubchem.ncbi.nlm.nih.gov/rest/pug/assay/aid/1645842/description/JSON), expected SHA256 `c3f83b3e66d90c6ef58e439c2b5da40976f2d50545df124bb7e0277f903aa138`.

## Run

The builder was tested with Python 3.12.0, pandas 2.3.3 and RDKit 2026.03.3. From the isolated `analysis_source` directory:

```sh
python -B cycle08_data/rebuild_ncats_inputs.py --raw cycle08_data/NCATS_AID1645842_CYP2C9.csv --output cycle08_data
python -B cycle08_data/build_ncats_fixed_labels.py
```

The first command writes:

- `NCATS_CYP2C9_candidates.csv`: 5,242 SID records, including three unparseable/missing structures; SHA256 `1df484e2fbb07762cd3b1b3651e7210161949864587b46cd03633d4455e7b7cc`.
- `NCATS_CYP2C9_replicates.csv`: 5,626 reported curve records, retaining original replicate numbers and dose columns.
- `NCATS_Octant_CYP2C9_structure_mapping.csv`: 112 canonical/neutral-parent matches. The two mapping types can describe the same match and must not be counted as independent compounds.
- `NCATS_raw_input_rebuild.json`: counts and input hashes using portable identifiers.

Canonical isomeric SMILES come from RDKit parsing; neutral parents use Cleanup, FragmentParent and Uncharger. Replicate columns are expanded for records with a reported curve class; pIC50 is the negative of Fit_LogAC50. Missing values remain missing. The mapping uses complete CYP2C9 training measurements and blinded test identities. The later scoring stage separately excludes connectivity overlap against all Octant training structures, so the 5,012-parent intermediate eligibility count differs from the final 4,764-candidate scoring panel.

After restoring the Octant `cycle06/cyp2c9/structures.csv` and `early_labels.csv`, the two frozen encoders, their fixed checkpoints and implementation dependencies documented in the parent README, run:

```sh
python -B cycle08_ncats/score.py
python -B cycle08_ncats/evaluate.py
python -B cycle09/external/same_cohort_sensitivity.py
```

This recomputes both frozen representations and refits the historical downstream LightGBM models. It does not train the pretrained encoder weights. The historical NCATS driver includes absolute-point and interval objectives plus latent/permuted controls; it is not the full Octant three-objective factorial. Its evaluation includes the original scaffold resampling. `cycle08_independent/ncats_metric_sensitivity.py` optionally recreates the earlier descriptive comparison whose MAE and shortlist denominators differ; the 1,765-candidate dose-supported comparison is provided by `same_cohort_sensitivity.py`.

## Validation and limits

On 11 December 2026, independent raw reconstruction reproduced the candidate CSV byte for byte and every value in the 5,626-row replicate and 112-row mapping tables. Their serialization/column order differed from the historical tables, while all three downstream fixed-label CSV files reproduced exactly. Recomputed Mol2Mol and ChemGPT score files for 4,764 candidates were byte-identical to their historical frozen outputs; maximum absolute score difference was zero. Full-catalogue labels and metrics, all six paired bounds, and dose-supported same-cohort tables also reproduced exactly. This validates reconstruction from the archived assay export and refitting in the recorded local environment; it does not recreate wet-lab measurements, fit the original dose-response curves, establish an independent dataset, or test a fresh package installation.

Source data, checkpoint files and third-party implementations retain their original terms. This script and documentation do not assign a new license to those materials.
