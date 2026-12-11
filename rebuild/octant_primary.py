from pathlib import Path
from runpy import run_path
import sys

import pandas as pd

folder = Path(sys.argv[1]).resolve() / "paper_revision_round2/analyses/objectives"
analysis = run_path(str(folder / "evaluate_objectives.py"))
path = folder / "locked_predictions.csv"
table = pd.read_csv(path).set_index("candidate_id")
core = table[table.seed.eq(20261120)].drop(columns="seed")
labels, _ = analysis["assays"](core)
evaluated = [
    analysis["evaluate"](frame.drop(columns="seed"), labels, "reseed_0.7", int(seed))
    for seed, frame in table.groupby("seed")
]
for idx, name in enumerate(("seed_cells.csv", "seed_pairs.csv")):
    pd.concat([item[idx] for item in evaluated]).to_csv(folder / name, index=False)
