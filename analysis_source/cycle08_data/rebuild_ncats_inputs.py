from pathlib import Path
import argparse
import hashlib
import json
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem.MolStandardize import rdMolStandardize as std

parser = argparse.ArgumentParser()
parser.add_argument('--raw', required=True, type=Path)
parser.add_argument('--output', required=True, type=Path)
args = parser.parse_args()
OUT = args.output.resolve()
ROOT = OUT.parent
OUT.mkdir(parents=True, exist_ok=True)
RDLogger.DisableLog('rdApp.*')

def structures(table):
    mols = [Chem.MolFromSmiles(s) if isinstance(s, str) else None for s in table.smiles]
    table['canonical_smiles'] = [Chem.MolToSmiles(m) if m else None for m in mols]
    table['parent_smiles'] = [Chem.MolToSmiles(std.Uncharger().uncharge(std.FragmentParent(std.Cleanup(m)))) if m else None for m in mols]
    return table

source = args.raw.resolve()
assert hashlib.sha256(source.read_bytes()).hexdigest() == '4769c177d824b05be4c7f2807a548f77f59be548b78fdc6ac473a91e4a851658'
expected = {
    'cycle05_data/cyp-challenge-TRAIN_inhibition.csv': 'b8f79addd266fb6f9f4c222c5e4e73d926362328b6a8d2841871a54e46bd2278',
    'cycle05_data/cyp-challenge-TEST-BLINDED.csv': 'a342f8444a8dcb531ca12f3685293f0bd6c36ae9073f491e44a9bc1cc4b741f9',
}
for name, digest in expected.items():
    assert hashlib.sha256((ROOT / name).read_bytes()).hexdigest() == digest, name
raw = pd.read_csv(source, skiprows=range(1, 6), low_memory=False)
assert len(raw) == 5242 and raw.PUBCHEM_SID.is_unique
candidates = structures(pd.DataFrame({'candidate_id': 'SID' + raw.PUBCHEM_SID.astype(int).astype(str), 'smiles': raw.PUBCHEM_EXT_DATASOURCE_SMILES}))
candidates['valid_structure'] = candidates.canonical_smiles.notna()
candidates['PUBCHEM_CID'] = raw.PUBCHEM_CID.astype(float)
candidates.to_csv(OUT / 'NCATS_CYP2C9_candidates.csv', index=False)
replicates = []
for replicate in range(1, 6):
    suffix = f'-Replicate_{replicate}'
    cols = [c for c in raw if c.endswith(suffix)]
    common = candidates[['candidate_id', 'smiles', 'canonical_smiles', 'parent_smiles', 'PUBCHEM_CID']].assign(PUBCHEM_ACTIVITY_OUTCOME=raw.PUBCHEM_ACTIVITY_OUTCOME)
    frame = pd.concat([common, raw[cols].rename(columns={c: c[:-len(suffix)] for c in cols})], axis=1)
    frame = frame.loc[frame.Fit_CurveClass.notna()].copy()
    frame['replicate'] = replicate
    frame['pIC50'] = -frame.Fit_LogAC50
    replicates.append(frame)
curves = pd.concat(replicates, ignore_index=True)
assert len(curves) == 5626
curves.to_csv(OUT / 'NCATS_CYP2C9_replicates.csv', index=False)

training_path = ROOT / 'cycle05_data/cyp-challenge-TRAIN_inhibition.csv'
test_path = ROOT / 'cycle05_data/cyp-challenge-TEST-BLINDED.csv'
train = pd.read_csv(training_path)
test = pd.read_csv(test_path)
stem = 'CYP2C9_pIC50_direct_inhibition'
fields = ['Molecule_Name', 'SMILES', stem, stem + '_conf_low', stem + '_conf_high', stem + '_std']
train = train[fields].rename(columns=dict(zip(fields, ['candidate_id', 'smiles', 'pIC50', 'conf_low', 'conf_high', 'std'])))
train = structures(train)
train['canonical_isomeric_smiles'] = train.canonical_smiles
train['measurement_available'] = train[['pIC50', 'conf_low', 'conf_high', 'std']].notna().all(axis=1)
usable = train.loc[train.measurement_available & train.canonical_smiles.notna()].copy()
test = structures(test[['Molecule_Name', 'SMILES']].rename(columns={'Molecule_Name': 'candidate_id', 'SMILES': 'smiles'}))
test['canonical_isomeric_smiles'] = test.canonical_smiles
test['identity_seen_train_any_assay'] = test.canonical_smiles.isin(set(train.canonical_smiles.dropna()))
test['identity_seen_train_CYP2C9'] = test.canonical_smiles.isin(set(usable.canonical_smiles))
test['same_test_identity_count'] = test.groupby('canonical_smiles').candidate_id.transform('size')
matches = []
for split, table in [('train', usable), ('test', test)]:
    for field in ['canonical_smiles', 'parent_smiles']:
        frame = table.merge(candidates[['candidate_id', field]].dropna(), on=field, suffixes=('_octant', '_ncats'))
        frame['mapping_type'] = field
        frame['octant_split'] = split
        matches.append(frame)
mapping = pd.concat(matches, ignore_index=True)
assert len(mapping) == 112
mapping.to_csv(OUT / 'NCATS_Octant_CYP2C9_structure_mapping.csv', index=False)
report = {'raw_SIDs': len(raw), 'valid_structures': int(candidates.valid_structure.sum()), 'replicate_rows': len(curves), 'mapping_rows': len(mapping), 'mapping_counts': {str(k): int(v) for k, v in mapping.groupby(['octant_split', 'mapping_type']).size().items()}, 'source_sha256': {(p.name if p == source else p.relative_to(ROOT).as_posix()): hashlib.sha256(p.read_bytes()).hexdigest() for p in [source, training_path, test_path]}, 'scope': 'Rebuilt from the archived original AID CSV, original Octant training CSV and blinded structure CSV; no historical prepared tables or model scores are read.'}
(OUT / 'NCATS_raw_input_rebuild.json').write_text(json.dumps(report, indent=2), encoding='utf-8')
print(json.dumps(report, indent=2))
