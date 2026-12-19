"""Record ETKDG/MMFF94 convergence outcomes for the exact conformer protocol."""
from pathlib import Path
import hashlib,json,datetime
import pandas as pd
from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit import rdBase
ROOT=Path(__file__).resolve().parents[2];OUT=ROOT/'experiment/ligand_based';SEED=20261219
def sha(p):
 h=hashlib.sha256();h.update(Path(p).read_bytes());return h.hexdigest()
def main():
 cand=pd.read_csv(ROOT/'experiment/final_selection/final_candidates_5.csv',keep_default_na=False)
 d=json.loads((OUT/'reference/CHEMBL4435170.json').read_text(encoding='utf-8'))
 dm=Chem.MolFromSmiles(d['molecule_structures']['canonical_smiles'])
 for atom in dm.GetAtoms(): atom.SetIsotope(0)
 deuc=Chem.MolToSmiles(dm,canonical=True,isomericSmiles=True)
 structures=[(r.candidate_label,r.model_smiles) for r in cand.itertuples()]+[('deucravacitinib',deuc)]
 results=[]
 for name,smi in structures:
  m=Chem.AddHs(Chem.MolFromSmiles(smi));p=AllChem.ETKDGv3();p.randomSeed=SEED;p.pruneRmsThresh=.5;p.numThreads=1
  ids=list(AllChem.EmbedMultipleConfs(m,numConfs=50,params=p)); statuses=[]
  for cid in ids:
   if not AllChem.MMFFHasAllMoleculeParams(m): statuses.append({'conf_id':int(cid),'status':'PARAMETERS_UNAVAILABLE'});continue
   status=AllChem.MMFFOptimizeMolecule(m,confId=cid,mmffVariant='MMFF94',maxIters=2000)
   statuses.append({'conf_id':int(cid),'status':'converged' if status==0 else 'max_iterations_reached'})
  results.append({'molecule':name,'requested':50,'rmsd_pruned_embedded':len(ids),
   'converged':sum(x['status']=='converged' for x in statuses),
   'max_iterations_reached':sum(x['status']=='max_iterations_reached' for x in statuses),
   'parameter_unavailable':sum(x['status']=='PARAMETERS_UNAVAILABLE' for x in statuses),
   'failed_molecule':len(ids)==0,'per_conformer_status':statuses})
 audit={'created_utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),'rdkit_version':rdBase.rdkitVersion,
  'seed':SEED,'method':'ETKDGv3; 50 requested conformers; RMSD pruning 0.5 A; one thread; MMFF94; maxIters=2000; only converged conformers may enter score calculation.',
  'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in [ROOT/'experiment/final_selection/final_candidates_5.csv',OUT/'reference/CHEMBL4435170.json']},
  'molecules':results}
 (OUT/'conformer_optimization_audit.json').write_text(json.dumps(audit,indent=2,ensure_ascii=False),encoding='utf-8')
 # Synchronize the summarized protocol outcomes into the top-level analysis audit.
 ap=OUT/'ligand_analysis_audit.json';a=json.loads(ap.read_text(encoding='utf-8'))
 a['conformer_optimization_audit']='experiment/ligand_based/conformer_optimization_audit.json'
 a['failed_molecules']=[r['molecule'] for r in results if r['failed_molecule']]
 ap.write_text(json.dumps(a,indent=2,ensure_ascii=False),encoding='utf-8')
 print(json.dumps(results,ensure_ascii=False))
if __name__=='__main__':main()
