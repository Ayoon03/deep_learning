"""Fresh unconstrained 3D, fixed seeds, recorded failures, no crystal coordinates."""
import os
for k in ['OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS']:os.environ[k]='1'
from common import *
from concurrent.futures import ProcessPoolExecutor
import argparse,time
import numpy as np,pandas as pd
from rdkit import Chem,rdBase,RDLogger
from rdkit.Chem import AllChem

def prepare_one(row):
    ident=row['dock_id'];audit_path=BASE/'preparation'/f'{ident}.json';sdf=BASE/'inputs'/f'{ident}.sdf'
    if audit_path.exists():
        old=read(audit_path)
        assert old['SMILES']==row['model_smiles'] and old['RDKit']==rdBase.rdkitVersion
        if old['status']=='ok':assert sha(sdf)==old['sdf_sha256']
        return old
    RDLogger.DisableLog('rdApp.warning');start=time.perf_counter()
    seed=(SEED+int(hashlib.sha256(row['model_smiles'].encode()).hexdigest()[:8],16))%2147483647
    result=dict(dock_id=ident,SMILES=row['model_smiles'],RDKit=rdBase.rdkitVersion,seed=seed,status='failed',error='',attempts=[])
    try:
        original=Chem.MolFromSmiles(row['model_smiles'])
        if original is None:raise ValueError('RDKit could not parse/sanitize model_smiles')
        best=None
        for attempt in range(3):
            mol=Chem.AddHs(original)
            p=AllChem.ETKDGv3();p.randomSeed=seed;p.numThreads=1;p.pruneRmsThresh=.5;p.enforceChirality=True
            p.maxIterations=300 if attempt==0 else 1000;p.timeout=5 if attempt==0 else 10
            if attempt:p.useRandomCoords=True
            if attempt==2:p.useBasicKnowledge=False;p.useExpTorsionAnglePrefs=False
            try:
                ids=list(AllChem.EmbedMultipleConfs(mol,numConfs=3 if attempt==0 else 1,params=p))
                if not ids:raise ValueError('No embedded conformer')
                if AllChem.MMFFHasAllMoleculeParams(mol):
                    force='MMFF94s';optim=AllChem.MMFFOptimizeMoleculeConfs(mol,numThreads=1,maxIters=3000,mmffVariant='MMFF94s')
                elif AllChem.UFFHasAllMoleculeParams(mol):
                    force='UFF';optim=AllChem.UFFOptimizeMoleculeConfs(mol,numThreads=1,maxIters=3000)
                else:force='none';optim=[(-1,0.0) for _ in ids]
                choices=[]
                for cid,(code,energy) in zip(ids,optim):
                    candidate=Chem.Mol(mol);candidate.RemoveAllConformers();candidate.AddConformer(Chem.Conformer(mol.GetConformer(cid)),assignId=True)
                    observed=Chem.Mol(candidate);Chem.AssignStereochemistryFrom3D(observed,replaceExistingTags=True)
                    stereo_ok=Chem.RemoveHs(observed).HasSubstructMatch(original,useChirality=True)
                    if np.isfinite(candidate.GetConformer().GetPositions()).all() and stereo_ok:
                        choices.append((code!=0,float(energy),cid,candidate,force,code))
                if not choices:raise ValueError('No finite conformer preserving specified stereochemistry')
                best=min(choices,key=lambda x:(x[0],x[1],x[2]))
                result['attempts'].append(dict(attempt=attempt,conformers=len(ids),valid_stereo_conformers=len(choices)))
                break
            except Exception as exc:result['attempts'].append(dict(attempt=attempt,error=f'{type(exc).__name__}: {exc}'))
        if best is None:raise ValueError('3D generation failed after bounded retries; specified stereochemistry unchanged')
        _,energy,cid,mol,force,code=best
        # Translate to the box center only. No receptor/crystal-guided orientation or constraints.
        conf=mol.GetConformer();xyz=conf.GetPositions()
        heavy=[a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum()>1]
        shift=np.array(read(BOX)['center'])-xyz[heavy].mean(axis=0)
        for i,pos in enumerate(xyz):conf.SetAtomPosition(i,pos+shift)
        mol.SetProp('_Name',ident);mol.SetProp('dock_id',ident);mol.SetProp('representative_chembl_id',row['chembl_id'])
        mol.SetProp('preparation_SMILES',row['model_smiles'])
        with sdf.open('w',encoding='utf-8') as handle:
            writer=Chem.SDWriter(handle);writer.write(mol);writer.close()
        result.update(status='ok',heavy_atoms=len(heavy),force_field=force,force_field_converged=code==0,
            energy_kcal_mol=energy,formal_charge=Chem.GetFormalCharge(original),
            unspecified_stereocenters=sum(c=='?' for _,c in Chem.FindMolChiralCenters(original,includeUnassigned=True)),
            crystal_coordinates_used=False,stereochemistry_check=True,sdf_sha256=sha(sdf))
    except Exception as exc:result['error']=f'{type(exc).__name__}: {exc}'
    result['seconds']=time.perf_counter()-start;write(audit_path,result)
    return result

def main():
    parser=argparse.ArgumentParser();parser.add_argument('--benchmark',action='store_true');args=parser.parse_args()
    frame=pd.read_parquet(BASE/('benchmark_sampling_order.parquet' if args.benchmark else 'docking_units.parquet'))
    if args.benchmark:
        chosen=[];failures=[]
        with ProcessPoolExecutor(max_workers=8) as pool:
            for offset in range(0,len(frame),100):
                rows=frame.iloc[offset:offset+100].to_dict(orient='records')
                for row,result in zip(rows,pool.map(prepare_one,rows)):
                    if result['status']=='ok':chosen.append(row)
                    else:failures.append(result)
                if len(chosen)>=100:break
        assert len(chosen)>=100
        chosen=chosen[:100]
        pd.DataFrame(chosen).to_parquet(BASE/'benchmark/sample_100.parquet',index=False,compression='zstd')
        with (BASE/'benchmark/input_100.sdf').open('w',encoding='utf-8') as handle:
            for row in chosen:handle.write((BASE/'inputs'/f"{row['dock_id']}.sdf").read_text(encoding='utf-8'))
        write(BASE/'benchmark/preparation.json',dict(prepared_benchmark=100,failed_sample_attempts=failures,
            input_sha256=sha(BASE/'benchmark/input_100.sdf'),RDKit=rdBase.rdkitVersion,seed=SEED))
        print('BENCHMARK_INPUT_READY',len(chosen),'failed sample attempts',len(failures),flush=True)
    else:
        start=time.perf_counter();results=[]
        with ProcessPoolExecutor(max_workers=8) as pool:
            for i,result in enumerate(pool.map(prepare_one,frame.to_dict(orient='records')),1):
                results.append(result)
                if i%100==0:
                    write(BASE/'preparation_progress.json',dict(completed=i,total=len(frame),seconds=time.perf_counter()-start,updated_utc=utc()))
                    print('PREPARATION',i,'/',len(frame),flush=True)
        flat=[{k:v for k,v in r.items() if k!='attempts'} for r in results]
        pd.DataFrame(flat).to_parquet(BASE/'preparation_results.parquet',index=False,compression='zstd')
        write(BASE/'preparation_summary.json',dict(total=len(results),success=sum(r['status']=='ok' for r in results),
            failed=sum(r['status']!='ok' for r in results),elapsed_seconds=time.perf_counter()-start,
            unconverged_or_no_forcefield=sum(r['status']=='ok' and not r['force_field_converged'] for r in results),completed_utc=utc()))

if __name__=='__main__':main()
