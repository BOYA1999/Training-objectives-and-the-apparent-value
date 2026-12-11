# Rebuild the CYP2C9 analysis from source inputs

Use 64-bit Windows and Python 3.12 for the exact-byte checks. The archived CSV hashes include Windows line endings. The workflow was tested with Python 3.12.0 and CPU inference with two threads.

## Restore inputs

Install PyTorch 2.11.0+cu128 from the official PyTorch wheel index and install the remaining packages in the same environment.

```sh
python -m pip install torch==2.11.0+cu128 --index-url https://download.pytorch.org/whl/cu128
python -m pip install -r rebuild/requirements.txt
python rebuild/fetch_inputs.py --inputs ./source-inputs
```

[Input files](input_files.csv) gives the exact URLs, relative paths and SHA-256 digests. The loader also checks the historical REINVENT source blobs at commit 0f075b349ed22015e0406350c6f426701bb0815d and restores the SELFIES 1.0.4 wheel. Its four import edits keep SELFIES isolated under the historical adapter's private package name. An alternative is to restore the listed files and exact source folders manually. Use the archived snapshots if a current upstream export returns a different hash. Publisher terms apply to upstream inputs and weights. The pinned OpenADMET CYP card lists Apache-2.0 and the pinned PXR card lists CC BY 4.0. The ChemGPT model card gives research-use instructions but no separate weight license. The repository does not redistribute third-party weights.

## Re-extract embeddings, refit and evaluate

The two pinned hashes for the NCATS assay description refer to equivalent JSON serializations. The historical snapshot and the current anonymous PubChem response decoded to the same object.

```sh
python rebuild/run.py --inputs ./source-inputs --work ./rebuilt-cyp2c9
```

Use a new work directory. The workflow reconstructs Octant PXR assay windows and Octant CYP labels, rebuilds the NCATS candidate and curve inputs, and builds the Tox21 candidate panel from source exports and the exclusion tables. It re-extracts both frozen embeddings and refits the downstream LightGBM models. Outputs include the five-seed Octant hit and contrast tables, the full and dose-supported NCATS comparisons, and both Tox21 readings across three label rules, five seeds and four budgets. Per-step logs and the verified output hashes are written under the chosen work directory. The historical protocols and reference predictions in the repository remain intact. A newly written fit lock describes the new execution.

To rebuild the two Tox21 readings from historical predictions alone, use the [Tox21 raw-adjudication command](../tox21/RAW_REPLAY.md). To only recompute selected results from saved scores and labels, use the [fast offline verifier](../README.md).

For the other main figures and supplementary checks, the manuscript supplies the machine-readable figure data. [Archive input manifests](archive_inputs/) record the 65 original submitted prediction files and the source snapshots used to recompute the archive evaluation. The [analysis source guide](../analysis_source/README.md) maps the separate auxiliary entry points, including cross-endpoint, PXR neighbor, feature sampling and bootstrap analyses. The automated command above covers the principal Octant, NCATS and Tox21 computations.
