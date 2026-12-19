"""Reproducible ligand-based TYK2 JH2 cross-check; writes only under ligand_based."""
from pathlib import Path
import hashlib, json, urllib.request, datetime, time
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, rdMolAlign, rdMolDescriptors, Pharm2D
from rdkit.Chem.Pharm2D import Gobbi_Pharm2D, Generate
from rdkit import DataStructs
from rdkit.Chem import rdFingerprintGenerator
from rdkit import rdBase
from rdkit.DataStructs import TanimotoSimilarity
import matplotlib.pyplot as plt

ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/'experiment'/'ligand_based'
SEED=20261219
RDLogger.DisableLog('rdApp.warning')
def sha(p):
 h=hashlib.sha256(); h.update(Path(p).read_bytes()); return h.hexdigest()
def putj(path,obj): Path(path).write_text(json.dumps(obj,indent=2,ensure_ascii=False,allow_nan=False),encoding='utf-8')
def get_ccd_zsb():
 p=OUT/'reference'/'ZSB_ideal.sdf'
 if not p.exists():
  url='https://files.rcsb.org/ligands/download/ZSB_ideal.sdf'
  urllib.request.urlretrieve(url,p)
 ccd=Chem.SDMolSupplier(str(p),removeHs=False)[0]
 pdbmol=Chem.SDMolSupplier(str(ROOT/'experiment/receptor/8S9A_ZSB_A901.sdf'),removeHs=True)[0]
 if ccd is None or pdbmol is None: raise RuntimeError('CCD definition or PDB ligand pose could not be parsed')
 heavy=Chem.RemoveHs(ccd)
 match=heavy.GetSubstructMatch(pdbmol)
 if len(match)!=pdbmol.GetNumAtoms() or len(match)!=heavy.GetNumAtoms():
  raise RuntimeError('PDB ZSB heavy-atom graph does not match CCD ZSB definition')
 # Keep CCD bond orders/atom chemistry and transfer crystal coordinates by graph isomorphism.
 conf=Chem.Conformer(heavy.GetNumAtoms())
 pc=pdbmol.GetConformer()
 for pdb_i,ccd_i in enumerate(match): conf.SetAtomPosition(ccd_i,pc.GetAtomPosition(pdb_i))
 heavy.RemoveAllConformers(); heavy.AddConformer(conf,assignId=True)
 return Chem.AddHs(heavy,addCoords=True)
def make_confs(smiles,name):
 m=Chem.MolFromSmiles(smiles)
 if m is None: return None,[],'SMILES_PARSE_FAILED'
 m=Chem.AddHs(m)
 p=AllChem.ETKDGv3();p.randomSeed=SEED;p.pruneRmsThresh=.5;p.numThreads=1
 ids=list(AllChem.EmbedMultipleConfs(m,numConfs=50,params=p))
 good=[]
 for cid in ids:
  if AllChem.MMFFHasAllMoleculeParams(m):
   status=AllChem.MMFFOptimizeMolecule(m,confId=cid,mmffVariant='MMFF94',maxIters=2000)
   if status==0: good.append(cid)
  else: continue
 return m,good,None if good else 'NO_OPTIMIZED_CONFORMERS'
def main():
 for d in ['reference','usrcat','o3a','pharm2d','figures']: (OUT/d).mkdir(parents=True,exist_ok=True)
 candpath=ROOT/'experiment/final_selection/final_candidates_5.csv'
 activepath=ROOT/'experiment/activity_model/jh2_scaffold_split.csv'
 extpath=ROOT/'experiment/activity_model/enhancement/strict_classifier_external_scores.csv'
 zsbpath=OUT/'reference/ZSB_ideal.sdf'
 cand=pd.read_csv(candpath,keep_default_na=False)
 acts=pd.read_csv(activepath,keep_default_na=False); acts=acts[(acts.domain=='JH2')&(acts.split=='train')]
 assert len(acts)==312, f'Expected reused train-fold JH2 actives=312, found {len(acts)}'
 # Explicit activity corpus used for the non-leakage comparison is the complete 447; log train subset too.
 allact=pd.read_csv(ROOT/'experiment/activity_model/molecule_medians.csv',keep_default_na=False)
 allact=allact[allact.domain=='JH2'].drop_duplicates('model_smiles')
 if len(allact)!=447: raise RuntimeError(f'Expected 447 unique JH2 actives, found {len(allact)}')
 ext=pd.read_csv(extpath,keep_default_na=False)
 assert len(ext)==4521 and int(ext.label.sum())==68
 zsb=get_ccd_zsb()
 deuc='CC1=CC(=O)N(C2CC2)C(=O)N1c1cc(Nc2ccc(C(=O)NCC3CCCCC3)cc2)nc1'
 # Use the canonical ChEMBL parent structure from ChEMBL API; neutralize isotope tags only.
 # Canonical SMILES fetched here is audited with its source response.
 durl='https://www.ebi.ac.uk/chembl/api/data/molecule/CHEMBL4435170.json'
 dresp=urllib.request.urlopen(durl,timeout=30).read(); (OUT/'reference/CHEMBL4435170.json').write_bytes(dresp)
 dj=json.loads(dresp); deuc=dj['molecule_structures']['canonical_smiles']
 dm=Chem.MolFromSmiles(deuc)
 for a in dm.GetAtoms(): a.SetIsotope(0)
 deuc=Chem.MolToSmiles(dm,canonical=True,isomericSmiles=True)
 ids=[(r.candidate_label,r.chembl_id,r.model_smiles) for r in cand.itertuples()]+[('deucravacitinib','CHEMBL4435170',deuc)]
 refs={}; failures=[]; embedlog={}
 for name,cid,smi in ids:
  m,confs,err=make_confs(smi,name); refs[name]=(m,confs)
  embedlog[name]={'chembl_id':cid,'requested_conformers':50,'converged_unique_conformers':len(confs),'error':err,'ETKDGv3_seed':SEED,'RMSD_pruning_A':0.5,'threads':1,'MMFF_variant':'MMFF94','MMFF_max_iterations':2000}
  if err: failures.append(name)
 # ZSB heavy-atom crystal coordinates are retained; its graph and bond orders come from CCD.
 zprops=AllChem.MMFFGetMoleculeProperties(zsb)
 usrows=[]; o3rows=[]
 zdesc=rdMolDescriptors.GetUSRCAT(zsb)
 for name,cid,smi in ids:
  m,confs=refs[name]
  if not confs: usrows.append(dict(name=name,chembl_id=cid,USRCAT_max=None,conformers=0));o3rows.append(dict(name=name,chembl_id=cid,O3A_score=None,aligned_RMSD_A=None,conformers=0));continue
  us=[rdMolDescriptors.GetUSRScore(rdMolDescriptors.GetUSRCAT(m,confId=c),zdesc) for c in confs]
  usrows.append(dict(name=name,chembl_id=cid,USRCAT_max=float(max(us)),conformers=len(confs)))
  best=None
  for c in confs:
   props=AllChem.MMFFGetMoleculeProperties(m)
   o=rdMolAlign.GetO3A(m,zsb,props,zprops,prbCid=c,refCid=0)
   score=float(o.Score()); o.Align()
   pairs=o.Matches()
   if not pairs: continue
   pc=m.GetConformer(c); rc=zsb.GetConformer(0)
   rms=float(np.sqrt(np.mean([sum((np.asarray(pc.GetAtomPosition(a))-np.asarray(rc.GetAtomPosition(b)))**2) for a,b in pairs])))
   if best is None or score>best[0]: best=(score,rms)
  o3rows.append(dict(name=name,chembl_id=cid,O3A_score=best[0],aligned_RMSD_A=best[1],conformers=len(confs)))
 pd.DataFrame(usrows).to_csv(OUT/'usrcat/usrcat_scores.csv',index=False,encoding='utf-8-sig')
 pd.DataFrame(o3rows).to_csv(OUT/'o3a/o3a_scores.csv',index=False,encoding='utf-8-sig')
 # 2D Gobbi fingerprints: compare query to all 447 actives; same feature definition for eval pool.
 factory=Gobbi_Pharm2D.factory
 def fp(s):
  m=Chem.MolFromSmiles(s)
  return None if m is None else Generate.Gen2DFingerprint(m,factory)
 actfps=[fp(s) for s in allact.model_smiles]
 queryrows=[]
 for label,cid,smi in ids[:5]:
  q=fp(smi); vals=DataStructs.BulkTanimotoSimilarity(q,[x for x in actfps if x is not None]) if q else []
  queryrows.append(dict(candidate_label=label,chembl_id=cid,max_tc_pharm2d=max(vals) if vals else None,active_reference_n=len(vals)))
 pd.DataFrame(queryrows).to_csv(OUT/'pharm2d/pharm2d_max_tc.csv',index=False,encoding='utf-8-sig')
 # For the requested all-evaluation scatter, calculate max 2D similarity for each evaluation molecule.
 # Reference actives are training positives only to preserve split integrity.
 trainfps=[fp(s) for s in acts.model_smiles]; trainfps=[x for x in trainfps if x is not None]
 ph=[]
 for i,row in enumerate(ext.itertuples()):
  q=fp(row.model_smiles); tc=max(DataStructs.BulkTanimotoSimilarity(q,trainfps),default=np.nan) if q else np.nan
  ph.append(tc)
 ext['pharm2d_max_tc_train312']=ph
 # Morgan paired values already stored with the common external set.
 ext['morgan_max_tc_train312']=pd.to_numeric(ext.max_Tanimoto_training_312,errors='coerce')
 ext['is_final_candidate']=False
 ext.to_csv(OUT/'pharm2d/evaluation_4521_similarity.csv',index=False,encoding='utf-8-sig')
 rho=float(spearmanr(ext.morgan_max_tc_train312,ext.pharm2d_max_tc_train312,nan_policy='omit').statistic)
 fig,ax=plt.subplots(figsize=(6.30,4.0),layout='constrained')
 bg=ext; ax.scatter(bg.morgan_max_tc_train312,bg.pharm2d_max_tc_train312,s=8,c='#9a9a9a',alpha=.40,label='독립 평가 집합')
 gen=rdFingerprintGenerator.GetMorganGenerator(radius=2,fpSize=2048,includeChirality=True)
 mrefs=[gen.GetFingerprint(Chem.MolFromSmiles(s)) for s in acts.model_smiles]
 candrows=[]
 for r in cand.itertuples():
  q=Chem.MolFromSmiles(r.model_smiles); qfp=gen.GetFingerprint(q)
  morgan=max(DataStructs.TanimotoSimilarity(qfp,x) for x in mrefs)
  pharm=max(DataStructs.BulkTanimotoSimilarity(fp(r.model_smiles),trainfps))
  candrows.append(dict(candidate_label=r.candidate_label,chembl_id=r.chembl_id,morgan_max_tc_train312=morgan,pharm2d_max_tc_train312=pharm))
 hi=pd.DataFrame(candrows)
 hi.to_csv(OUT/'pharm2d/candidate_similarity_for_scatter.csv',index=False,encoding='utf-8-sig')
 ax.scatter(hi.morgan_max_tc_train312,hi.pharm2d_max_tc_train312,s=54,c='#c43c39',edgecolors='black',linewidths=.45,label='최종 후보 5개',zorder=4)
 for r in hi.itertuples(): ax.annotate(r.chembl_id,(r.morgan_max_tc_train312,r.pharm2d_max_tc_train312),xytext=(4,3),textcoords='offset points',fontsize=6)
 ax.set_xlabel('최대 Tanimoto 유사도 (Morgan 지문)');ax.set_ylabel('최대 Tanimoto 유사도 (Gobbi 파마코포어)');ax.legend(frameon=False,fontsize=8)
 ax.text(.02,.97,f'Spearman ρ = {rho:.3f}',transform=ax.transAxes,va='top',fontsize=9)
 fig.set_size_inches(160/25.4,105/25.4); fig.savefig(OUT/'figures/morgan_vs_pharm2d.png',dpi=300);plt.close(fig)
 audit={'created_utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),'rdkit_version':rdBase.rdkitVersion,'seed':SEED,'conformer_protocol':'ETKDGv3, 50 requested, RMSD pruning 0.5 A, one thread; MMFF94 maxIters=2000; only status=0 converged conformers used for scores','conformers':embedlog,'failed_molecules':failures,
 'inputs':{str(p.relative_to(ROOT)):sha(p) for p in [candpath,activepath,extpath,zsbpath,ROOT/'experiment/receptor/8S9A_ZSB_A901.sdf',ROOT/'experiment/activity_model/molecule_medians.csv']},
 'ccd_source':'RCSB PDB Chemical Component Dictionary ZSB ideal SDF supplies atom/bond graph and bond orders; heavy-atom crystal coordinates from experiment/receptor/8S9A_ZSB_A901.sdf transferred after complete graph isomorphism; hydrogens added using RDKit',
 'deucravacitinib_source':durl,'deucravacitinib_canonical_isotope_free_smiles':deuc,
 'evaluation_reuse':'Reused experiment/activity_model/enhancement/strict_classifier_external_scores.csv (4521 rows, 68 positive, 4453 assumed-negative), and existing jh2_scaffold_split.csv; no new split created.',
 'pharm2d_reference':'447 unique JH2 actives for candidate max Tc; 312 original train-fold actives for unbiased all-evaluation scatter; Gobbi 2D pharmacophore fingerprint; no Morgan or docking values used as model inputs.',
 'scatter_spearman_rho':rho,'scatter_output':'experiment/ligand_based/figures/morgan_vs_pharm2d.png','zsb_conformer_source':'8S9A crystal heavy-atom coordinates with CCD-restored graph; candidate conformers generated with ETKDGv3 and MMFF94.',
 'caveats':['O3A is a ligand alignment score and does not establish binding or potency.','USRCAT score is a descriptor similarity to the CCD ideal ZSB conformation.','Pharm2D similarity is a structural pharmacophore comparison, not an activity prediction.']}
 putj(OUT/'ligand_analysis_audit.json',audit)
 stage={'created_utc':audit['created_utc'],'seed':SEED,'input_sha256':audit['inputs'],'method':audit['ccd_source'],'failed_molecules':failures}
 putj(OUT/'usrcat/usrcat_audit.json',{**stage,'method':'RDKit GetUSRCAT/GetUSRScore; maximum across ETKDGv3 conformers optimized with MMFF94; RMSD pruning 0.5 A; CCD-defined ZSB reference.'})
 putj(OUT/'o3a/o3a_audit.json',{**stage,'method':'RDKit GetO3A; maximum O3A score across ETKDGv3/MMFF94 conformers; aligned RMSD calculated over O3A atom correspondences.'})
 putj(OUT/'pharm2d/pharm2d_audit.json',{**stage,'method':'RDKit Gobbi_Pharm2D 2D fingerprints; candidate maximum Tanimoto against 447 active molecules; all-evaluation scatter uses shared 312 active training-fold molecules for both axes to prevent fold leakage.'})
 print(json.dumps({'rho':rho,'usrcat':usrows,'o3a':o3rows,'pharm2d':queryrows,'failures':failures},ensure_ascii=False))
if __name__=='__main__': main()
