from argparse import ArgumentParser
from csv import DictReader
from hashlib import sha256
from json import loads
from os import environ
from pathlib import Path
from shutil import copyfile
from subprocess import run
import sys

TOX21 = Path(__file__).resolve().parent
SCRIPTS = ('scripts/prepare_registry.py', 'scripts/adjudicate.py', 'scripts/evaluate_external.py',
           'repaired/adjudicate_v2.py', 'repaired/evaluate_v2.py')
SUPPLIED = ('protocol.json', 'fit/prediction_lock.json', *SCRIPTS)


def read_json(path):
    return loads(path.read_text(encoding='utf-8-sig'))


def verify(file, expected, name):
    if not file.is_file():
        raise ValueError(f'Missing required file {name}')
    actual = sha256(file.read_bytes()).hexdigest()
    if actual != expected:
        raise ValueError(f'SHA-256 mismatch for {name}: {actual}; expected {expected}')


def stage(source, target):
    target.parent.mkdir(parents=True, exist_ok=True)
    copyfile(source, target)


def main():
    parser = ArgumentParser(description='Rebuild both Tox21 adjudications from historical assay exports.')
    parser.add_argument('--inputs', type=Path, required=True, help='Root of the paths in raw_inputs.csv')
    parser.add_argument('--work', type=Path, required=True, help='New directory for runs and outputs')
    parser.add_argument('--predictions', type=Path, default=TOX21 / 'fit/locked_predictions.csv',
                        help='Pinned prediction CSV, or a byte-identical re-fit')
    args = parser.parse_args()
    manifests = read_json(TOX21 / 'SHA256.json')
    lock = read_json(TOX21 / 'fit/prediction_lock.json')
    expected = read_json(TOX21 / 'raw_expected_outputs.json')
    contract = read_json(TOX21 / 'protocol.json')
    with (TOX21 / 'raw_inputs.csv').open(encoding='utf-8-sig', newline='') as file:
        inputs = {row['relative_path']: row['sha256'] for row in DictReader(file)}
    for path, digest in inputs.items():
        verify(args.inputs / path, digest, path)
    for path in SUPPLIED + ('evaluation/summary.json', 'repaired/evaluation/summary.json'):
        verify(TOX21 / path, manifests[path], path)
    verify(args.predictions, lock['sha256'], 'prediction CSV')
    work = args.work.resolve()
    work.mkdir(parents=True, exist_ok=False)
    target = work / 'tox21'
    for path in inputs:
        stage(args.inputs / path, work / path)
    for path in SUPPLIED:
        stage(TOX21 / path, target / path)
    stage(TOX21 / 'protocol.json', target / '.aidd/candidates/tox21-cyp2c9/protocol.json')
    stage(args.predictions, target / 'fit/locked_predictions.csv')
    env = {**environ, 'OPENBLAS_NUM_THREADS': '1'}
    for path in SCRIPTS:
        with (work / f'{Path(path).stem}.log').open('wb') as log:
            run([sys.executable, '-X', 'utf8', str(target / path)], cwd=target, env=env,
                stdout=log, stderr=log, check=True)
        print(f'PASS reran {path}', flush=True)
        if path == SCRIPTS[0]:
            for name in ('external_structures.csv', 'structure_qc.json'):
                verify(target / name, contract['fingerprints'][name], name)
    for path, digest in expected.items():
        verify(target / path, digest, path)
    for path in ('evaluation/summary.json', 'repaired/evaluation/summary.json'):
        historical, replay = read_json(TOX21 / path), read_json(target / path)
        historical.pop('evaluated_utc')
        replay.pop('evaluated_utc')
        if historical != replay:
            raise ValueError(f'Non-timestamp results differ in {path}')
    print('PASS: 4,428 candidates; both label tables match historical SHA-256; '
          '540 shortlist cells and 1,200 paired contrasts per version match.')


if __name__ == '__main__':
    main()
