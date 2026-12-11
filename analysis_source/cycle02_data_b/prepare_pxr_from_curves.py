from pathlib import Path
import numpy as np,pandas as pd
from rdkit import Chem
from rdkit.Chem.Scaffolds import MurckoScaffold
p=Path(__file__).resolve().parent
canon=lambda s:Chem.MolToSmiles(Chem.MolFromSmiles(s),isomericSmiles=True)
cols={'Molecule Name':'compound_id','SMILES':'smiles','OCNT Batch':'batch_id','pEC50':'pec50','pEC50_std.error (-log10(molarity))':'pec50_se','pEC50_ci.lower (-log10(molarity))':'pec50_ci_lower','pEC50_ci.upper (-log10(molarity))':'pec50_ci_upper','Emax.vs.pos.ctrl_estimate (dimensionless)':'emax_relative','Emax.vs.pos.ctrl_ci.lower (dimensionless)':'emax_relative_ci_lower','Emax.vs.pos.ctrl_ci.upper (dimensionless)':'emax_relative_ci_upper'}
train=pd.read_csv(p/'pxr-challenge_TRAIN.csv').rename(columns=cols)
test=pd.concat([pd.read_csv(p/'pxr-challenge_TEST_PHASE_1_UNBLINDED.csv'),pd.read_csv(p/'pxr-challenge_TEST_PHASE_2_UNBLINDED.csv')],ignore_index=True).rename(columns=cols)
for split,d in [('train',train),('test',test)]:
 d['canonical_smiles']=d.smiles.map(canon)
 d['scaffold']=d.canonical_smiles.map(lambda s:MurckoScaffold.MurckoScaffoldSmiles(smiles=s))
 drc=pd.read_parquet(p/f'pxr-challenge_DRC_plot_data_{"TRAIN" if split=="train" else "TEST_UNBLINDED"}.parquet')
 bounds={}
 for name,g in drc.groupby('Molecule Name'):
  cs=np.concatenate(g.concentration_m.to_numpy()); cs=cs[cs>0]
  bounds[name]=(-np.log10(cs.max()),-np.log10(cs.min()))
 d['drc_min_observed_pconc']=d.compound_id.map(lambda k:bounds[k][0] if k in bounds else np.nan)
 d['drc_max_observed_pconc']=d.compound_id.map(lambda k:bounds[k][1] if k in bounds else np.nan)
 d['pec50_outside_observed_dose_range']=(d.pec50<d.drc_min_observed_pconc)|(d.pec50>d.drc_max_observed_pconc)
 d['dataset_split']=split
 if 'phase' not in d: d['phase']=0
 d.to_csv(p/f'pxr_prepared_{split}.csv',index=False)
