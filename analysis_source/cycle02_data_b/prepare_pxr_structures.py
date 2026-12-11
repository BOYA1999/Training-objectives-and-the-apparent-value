import json
from pathlib import Path
import pandas as pd
from rdkit import Chem, DataStructs, rdBase
from rdkit.Chem import rdFingerprintGenerator

b = Path(__file__).resolve().parent
out = b / 'structures'
out.mkdir(exist_ok=True)
t = pd.read_csv(b / 'pxr-challenge_TRAIN.csv')
c = pd.read_csv(b / 'pxr-challenge_counter-assay_TRAIN.csv')
j = t.merge(c[['Molecule Name', 'pEC50']], on='Molecule Name', suffixes=('', '_counter'), validate='one_to_one')
s = j[(j.pEC50 >= 6) & (j.pEC50 - j.pEC50_counter >= 1.5)].sort_values('Molecule Name')
s = s.rename(columns={'Molecule Name': 'parent_id', 'SMILES': 'parent_smiles'})
s[['parent_id', 'parent_smiles']].to_csv(out / 'pxr_parent_seeds.csv', index=False)
s[['parent_id', 'pEC50', 'pEC50_counter']].to_csv(b / 'pxr_seed_reconstruction_evidence.csv', index=False)
g = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048, includeChirality=False)
fps = [g.GetFingerprint(Chem.MolFromSmiles(x)) for x in s.parent_smiles]
blind = pd.read_csv(b / 'pxr-challenge_TEST_BLINDED.csv').rename(columns={'Molecule Name': 'candidate_id', 'SMILES': 'smiles'})
assert blind.candidate_id.is_unique and len(s) == 46
rows, edges, audit = [], [], []
for r in blind.itertuples(index=False):
    scores = DataStructs.BulkTanimotoSimilarity(g.GetFingerprint(Chem.MolFromSmiles(r.smiles)), fps)
    best = max(scores)
    ties = [i for i, v in enumerate(scores) if abs(v - best) < 1e-12]
    idx = ties[0]
    valid = [i for i, v in enumerate(scores) if v > 0.4]
    p = s.iloc[idx]
    status = 'inferred_nearest_reconstructed_seed' if valid else 'unresolved_no_seed_above_0.4'
    rows.append([r.candidate_id, r.smiles, p.parent_id if valid else '', p.parent_smiles if valid else '', status, best, len(valid), '|'.join(s.iloc[ties].parent_id)])
    audit.append([r.candidate_id, p.parent_id, best, len(ties)])
    for i in valid:
        edges.append([r.candidate_id, s.iloc[i].parent_id, scores[i]])
columns = ['candidate_id', 'smiles', 'parent_id', 'parent_smiles', 'parent_mapping_status', 'parent_tanimoto', 'eligible_parent_count', 'nearest_parent_ids']
d = pd.DataFrame(rows, columns=columns)
d.to_csv(out / 'pxr_candidates.csv', index=False)
pd.DataFrame(edges, columns=['candidate_id', 'parent_id', 'tanimoto']).to_csv(out / 'pxr_parent_edges.csv', index=False)
pd.DataFrame(audit, columns=['candidate_id', 'nearest_seed_id', 'tanimoto', 'nearest_tie_count']).to_csv(out / 'pxr_parent_mapping_audit.csv', index=False)
t[['Molecule Name', 'SMILES']].rename(columns={'Molecule Name': 'candidate_id', 'SMILES': 'smiles'}).to_csv(out / 'pxr_training_structures.csv', index=False)
summary = {'rdkit_version': rdBase.rdkitVersion, 'candidates': len(d), 'reconstructed_seeds': len(s), 'mapped': int((d.eligible_parent_count > 0).sum()), 'unresolved': int((d.eligible_parent_count == 0).sum()), 'multiple_eligible': int((d.eligible_parent_count > 1).sum()), 'edges': len(edges), 'distinct_assigned_parents': d.loc[d.eligible_parent_count > 0, 'parent_id'].nunique(), 'nearest_ties': int((pd.DataFrame(audit)[3] > 1).sum())}
(b / 'pxr_parent_mapping_summary.json').write_text(json.dumps(summary, indent=2), encoding='utf-8')
print(json.dumps(summary))
