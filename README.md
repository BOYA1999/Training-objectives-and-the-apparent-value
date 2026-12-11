# Reproduce the CYP2C9 analyses

## Replay the saved results

Use Python 3.10 or later. Clone the repository and run the verifier from its root.

```sh
git clone https://github.com/BOYA1999/Training-objectives-and-the-apparent-value.git
cd Training-objectives-and-the-apparent-value
python verify_release.py
```

The verifier checks the file hashes in `FILE_MANIFEST.csv` and runs the [Octant and NCATS replay](reproducibility/README.md) and the [corrected Tox21 replay](tox21/README.md). Both use the saved scores and assay labels. Look for three `PASS` lines. Once the files are local, the verifier runs offline with the Python standard library.

To reproduce a specific manuscript version, check out the full commit cited with that version before running the verifier.

## Redraw the archived Figure 2

Copy `figures/fig2/` to a separate working directory. In that copy, use Python 3.12 and install the native Cairo library for CairoSVG, then run:

```sh
python -m pip install -r requirements.txt
python plot_allocation_cases.py
```

The script checks the case selection and ranks from the saved inputs, then writes the figure files, plotted CSV and validation report. See the [Figure 2 instructions](figures/fig2/README.md) for the files and dependencies.

## Work from upstream inputs

Follow the [source-input rebuilding guide](rebuild/README.md) to restore the original assay exports and the frozen checkpoints, re-extract embeddings, and fit the downstream models for Octant, NCATS and Tox21. To run just the two Tox21 adjudications and compare the three label rules, use [the Tox21 raw-replay command](tox21/RAW_REPLAY.md).
