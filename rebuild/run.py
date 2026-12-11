from argparse import ArgumentParser
import csv
from hashlib import sha256
import json
from os import environ
from pathlib import Path
from shutil import copy2, copytree
from subprocess import run
import sys

here = Path(__file__).resolve().parent
repo = here.parent
parser = ArgumentParser(description="Rebuild the Octant, NCATS and Tox21 CYP2C9 results in a new directory.")
parser.add_argument("--inputs", type=Path, required=True)
parser.add_argument("--work", type=Path, required=True)
args = parser.parse_args()
inputs, work = args.inputs.resolve(), args.work.resolve()
with (here / "input_files.csv").open(encoding="utf-8", newline="") as handle:
    manifest = list(csv.DictReader(handle))

def digest(path):
    return sha256(path.read_bytes()).hexdigest()

for row in manifest:
    path = inputs / row["path"]
    if not path.is_file() or digest(path) not in {row["sha256"], row["sha256_alt"]}:
        raise ValueError(f"Restore the historical input listed in input_files.csv: {row['path']}")
for subtree in ("analysis_source/models_outputs/reinvent_minimal", "analysis_source/cycle07_model/vendor/selfies"):
    if not (inputs / subtree).is_dir():
        raise ValueError(f"Missing upstream source folder {subtree}")

work.mkdir(parents=True, exist_ok=False)
analysis = work / "analysis_source"
tox = work / "tox21"
copytree(repo / "analysis_source", analysis)
for subtree in ("analysis_source/models_outputs/reinvent_minimal", "analysis_source/cycle07_model/vendor/selfies"):
    copytree(inputs / subtree, work / subtree)
for row in manifest:
    rel = row["path"]
    target = work / rel
    target.parent.mkdir(parents=True, exist_ok=True)
    copy2(inputs / rel, target)
for rel in ("protocol.json", "scripts/prepare_registry.py", "scripts/fit_external.py"):
    target = tox / rel
    target.parent.mkdir(parents=True, exist_ok=True)
    copy2(repo / "tox21" / rel, target)
contract = tox / ".aidd/candidates/tox21-cyp2c9/protocol.json"
contract.parent.mkdir(parents=True)
copy2(tox / "protocol.json", contract)
logdir = work / "logs"
logdir.mkdir()
env = {**environ, "HF_HUB_OFFLINE": "1", "PYTHONDONTWRITEBYTECODE": "1"}

def step(name, script, *values):
    log = logdir / f"{name}.log"
    with log.open("wb") as handle:
        status = run([sys.executable, "-X", "utf8", "-u", str(script), *map(str, values)],
                     cwd=work, stdout=handle, stderr=handle, env=env)
    if status.returncode:
        raise RuntimeError(f"{name} failed with exit {status.returncode}. See {log}.")
    print(f"PASS {name}", flush=True)

pxr = analysis / "cycle02_data_b"
stage_pxr = pxr / "prepare_pxr_from_curves.py"
step("pxr_raw", stage_pxr)
step("pxr_structures", pxr / "prepare_pxr_structures.py")
step("pxr_labels", pxr / "prepare_pxr_labels.py")
step("octant_prepare", analysis / "cycle06/prepare.py")
ncats_data = analysis / "cycle08_data"
step("ncats_raw", ncats_data / "rebuild_ncats_inputs.py", "--raw", ncats_data / "NCATS_AID1645842_CYP2C9.csv", "--output", ncats_data)
step("ncats_labels", ncats_data / "build_ncats_fixed_labels.py")
step("tox21_registry", tox / "scripts/prepare_registry.py")
step("octant_fit", analysis / "paper_revision_round2/analyses/objectives/fit_seeds.py")
step("octant_hit_counts", here / "octant_primary.py", analysis)
step("ncats_fit", analysis / "cycle08_ncats/score.py")
step("ncats_eval", analysis / "cycle08_ncats/evaluate.py")
step("ncats_same_cohort", analysis / "cycle09/external/same_cohort_sensitivity.py")
step("tox21_fit", tox / "scripts/fit_external.py")
step("tox21_both_decoders", repo / "tox21/rebuild_raw.py", "--inputs", work, "--work", work / "tox21_adjudication",
     "--predictions", tox / "fit/locked_predictions.csv")
with (here / "expected_outputs.csv").open(encoding="utf-8", newline="") as handle:
    expected = {row["path"]: row["sha256"] for row in csv.DictReader(handle)}
for name, sha in expected.items():
    if digest(work / name) != sha:
        raise ValueError(f"Rebuilt output differs from the historical SHA-256: {name}")
(work / "verification.json").write_text(
    json.dumps({"status": "verified", "output_sha256": expected}, indent=2) + "\n", encoding="utf-8")
print(f"PASS {len(expected)} historical output digests", flush=True)
