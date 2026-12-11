from argparse import ArgumentParser
import csv
from hashlib import sha1, sha256
from io import BytesIO
import json
from pathlib import Path
import re
from urllib.request import Request, urlopen
from zipfile import ZipFile

here = Path(__file__).resolve().parent
parser = ArgumentParser(description="Restore source assets and verify historical hashes.")
parser.add_argument("--inputs", type=Path, required=True)
args = parser.parse_args()
root = args.inputs.resolve()

def get(url):
    with urlopen(Request(url, headers={"User-Agent": "CYP2C9-rebuild"}), timeout=120) as response:
        return response.read()

def write(target, data):
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_bytes(data)

def fetch(path, url, digest, alternate=""):
    accepted = {value for value in (digest, alternate) if value}
    if path.is_file() and sha256(path.read_bytes()).hexdigest() in accepted:
        return
    data = get(url)
    actual = sha256(data).hexdigest()
    if actual not in accepted:
        raise ValueError(f"Upstream snapshot differs at {url} (got {actual}, expected {digest})")
    write(path, data)
    print(f"PASS {path.relative_to(root).as_posix()}", flush=True)

with (here / "input_files.csv").open(encoding="utf-8", newline="") as handle:
    for row in csv.DictReader(handle):
        fetch(root / row["path"], row["source_url"], row["sha256"], row["sha256_alt"])

source = json.loads((here.parent / "analysis_source/source_manifest.json").read_text(encoding="utf-8"))
external = source["external_dependencies"]
reinvent = external["reinvent"]
reinvent_root = root / "analysis_source/models_outputs/reinvent_minimal"
commit = reinvent["tree_sha"]
archive_url = f"https://codeload.github.com/MolecularAI/REINVENT4/zip/{commit}"
expected_reinvent = reinvent["source_files"]
def blob_sha(data):
    return sha1(f"blob {len(data)}\0".encode() + data).hexdigest()
if not all((reinvent_root / row["path"]).is_file() and
           blob_sha((reinvent_root / row["path"]).read_bytes()) == row["git_blob_sha1"] for row in expected_reinvent):
    with ZipFile(BytesIO(get(archive_url))) as package:
        prefix = package.namelist()[0].split("/")[0]
        for row in expected_reinvent:
            data = package.read(f"{prefix}/{row['path']}")
            if blob_sha(data) != row["git_blob_sha1"]:
                raise ValueError(f"REINVENT source file differs: {row['path']}")
            write(reinvent_root / row["path"], data)
    print("PASS REINVENT source blobs", flush=True)

wheel = external["selfies"]["artifacts"][0]
vendor = root / "analysis_source/cycle07_model/vendor"
cached = root / "selfies-1.0.4-py3-none-any.whl"
fetch(cached, wheel["url"], wheel["sha256"])
with ZipFile(cached) as package:
    for name in package.namelist():
        if name.startswith("selfies/") and name.endswith(".py"):
            data = package.read(name)
            if name in ("selfies/encoder.py", "selfies/decoder.py", "selfies/kekulize.py"):
                data = re.sub(rb"(?m)^from selfies\.", b"from .", data)
            write(vendor / name, data)
        if name.endswith(".dist-info/LICENSE"):
            write(vendor / name, package.read(name))
print("PASS frozen input assets restored", flush=True)
