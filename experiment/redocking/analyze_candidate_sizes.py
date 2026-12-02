"""Non-docking 3D size analysis, bounded parallel batches, no receptor-guided conformers."""
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor,as_completed
import datetime,hashlib,json,time
import numpy as np
import pandas as pd
from scipy.spatial.distance import pdist, squareform
from scipy.spatial.transform import Rotation
from scipy.optimize import minimize
from rdkit import Chem,RDLogger,rdBase
from rdkit.Chem import AllChem,Lipinski

BASE=Path(__file__).resolve().parent
OUT=BASE/'candidate_sizes'
SOURCE=BASE.parent/'candidates_14322_all_predictions.parquet'
SEED=20261130
ROTATIONS=None

def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def write(path,obj):path.write_text(json.dumps(obj,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')
def init():
    global ROTATIONS
    RDLogger.DisableLog('rdApp.*')
    ROTATIONS=Rotation.random(64,random_state=SEED).as_matrix()

def fit_cube(xyz,radii):
    centered=xyz-xyz.mean(axis=0)
    _,_,vh=np.linalg.svd(centered,full_matrices=True)
    pca=vh.T
    if np.linalg.det(pca)<0:pca[:,0]*=-1
    rotations=np.concatenate([np.eye(3)[None],pca[None],ROTATIONS],axis=0)
    positions=np.einsum('ij,kjl->kil',centered,rotations)
    extents=(positions+radii[None,:,None]).max(axis=1)-(positions-radii[None,:,None]).min(axis=1)
    i=int(np.argmin(extents.max(axis=1)));best=extents[i];matrix=rotations[i]
    # Only potentially oversized conformers need a continuous orientation search.
    if best.max()>21.5:
        def objective(v):
            p=centered@Rotation.from_rotvec(v).as_matrix()
            return float(((p+radii[:,None]).max(axis=0)-(p-radii[:,None]).min(axis=0)).max())
        for start in [Rotation.from_matrix(matrix).as_rotvec(),np.zeros(3)]:
            fit=minimize(objective,start,method='Powell',options={'maxiter':120,'xtol':1e-5,'ftol':1e-6})
            candidate=Rotation.from_rotvec(fit.x).as_matrix();p=centered@candidate
            e=(p+radii[:,None]).max(axis=0)-(p-radii[:,None]).min(axis=0)
            if e.max()<best.max():best=e;matrix=candidate
    oriented=centered@matrix
    center=((oriented+radii[:,None]).max(axis=0)+(oriented-radii[:,None]).min(axis=0))/2
    return best,oriented-center

def calculate(payload):
    key,smiles=payload;start=time.perf_counter()
    mol0=Chem.MolFromSmiles(smiles);n=mol0.GetNumHeavyAtoms()
    record=dict(model_smiles=smiles,heavy_atoms=n,rotatable_bonds=Lipinski.NumRotatableBonds(mol0),status='pending',error='')
    mol=Chem.AddHs(mol0);seed=(SEED+int(hashlib.sha256(smiles.encode()).hexdigest()[:8],16))%2147483647
    try:
        params=AllChem.ETKDGv3();params.randomSeed=seed;params.numThreads=1;params.pruneRmsThresh=.5;params.maxIterations=300;params.timeout=5
        ids=list(AllChem.EmbedMultipleConfs(mol,numConfs=3,params=params));fallback=False
        if not ids:
            params.useRandomCoords=True;params.maxIterations=1500;params.timeout=10
            ids=list(AllChem.EmbedMultipleConfs(mol,numConfs=3,params=params));fallback=True
        if not ids:raise ValueError('ETKDG and random-coordinate retry failed')
        if AllChem.MMFFHasAllMoleculeParams(mol):
            method='MMFF94s';optimization=AllChem.MMFFOptimizeMoleculeConfs(mol,numThreads=1,maxIters=500,mmffVariant='MMFF94s')
        elif AllChem.UFFHasAllMoleculeParams(mol):
            method='UFF';optimization=AllChem.UFFOptimizeMoleculeConfs(mol,numThreads=1,maxIters=500)
        else:
            method='none';optimization=[(-1,float('nan')) for _ in ids]
        heavy_indices=[a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum()>1]
        radii=np.array([Chem.GetPeriodicTable().GetRvdw(mol.GetAtomWithIdx(i).GetAtomicNum()) for i in heavy_indices])
        measurements=[]
        for cid,(convergence,energy) in zip(ids,optimization):
            xyz=mol.GetConformer(cid).GetPositions()[heavy_indices]
            assert np.isfinite(xyz).all()
            distances=squareform(pdist(xyz)) if n>1 else np.zeros((1,1))
            length=float(distances.max());diameter=float((distances+radii[:,None]+radii[None,:]).max())
            extents,oriented=fit_cube(xyz,radii)
            measurements.append(dict(cid=cid,length=length,vdw_diameter=diameter,extents=extents,
                edge=float(extents.max()),converged=convergence==0,energy=float(energy) if np.isfinite(energy) else None,xyz=oriented))
        chosen=min(measurements,key=lambda r:r['edge'])
        # Distances measure center-to-center heavy-atom diameter, not a graph-path length.
        record.update(status='ok',force_field=method,conformers=len(ids),seed=seed,random_coordinate_retry=fallback,
            converged_conformers=sum(m['converged'] for m in measurements),
            max_heavy_atom_length_A=max(m['length'] for m in measurements),
            min_heavy_atom_length_A=min(m['length'] for m in measurements),
            max_vdw_diameter_A=max(m['vdw_diameter'] for m in measurements),
            min_sampled_cube_edge_A=chosen['edge'],
            best_extent_x_A=float(chosen['extents'][0]),best_extent_y_A=float(chosen['extents'][1]),best_extent_z_A=float(chosen['extents'][2]),
            any_sampled_conformer_fits_22A=chosen['edge']<=22,
            all_sampled_conformers_fit_22A=all(m['edge']<=22 for m in measurements),
            length_over_22A=any(m['length']>22 for m in measurements),
            all_sampled_diameters_over_cube_diagonal=all(m['vdw_diameter']>22*np.sqrt(3) for m in measurements))
        # Save the actual orientated coordinates for the largest/oversized examples only.
        block=''
        if chosen['edge']>21 or n>=60 or record['max_heavy_atom_length_A']>25:
            heavy=Chem.RemoveHs(mol);conf=heavy.GetConformer(chosen['cid'])
            for i,point in enumerate(chosen['xyz']):conf.SetAtomPosition(i,point)
            block=Chem.MolToMolBlock(heavy,confId=chosen['cid'])
    except Exception as exc:
        record.update(status='failed',error=type(exc).__name__+': '+str(exc));block=''
    record['seconds']=time.perf_counter()-start
    return record,block

def main():
    OUT.mkdir(exist_ok=True);(OUT/'batches').mkdir(exist_ok=True);(OUT/'large_structures').mkdir(exist_ok=True)
    source=pd.read_parquet(SOURCE);assert len(source)==14322
    unique=source[['model_smiles']].drop_duplicates().reset_index(drop=True)
    sig=dict(source_sha256=sha(SOURCE),script_sha256=sha(Path(__file__)),RDKit=rdBase.rdkitVersion,seed=SEED,
        requested_conformers=3,batch_size=500,rotation_samples=64,box_size_A=[22,22,22])
    state_path=OUT/'checkpoint.json'
    if state_path.exists():
        state=json.loads(state_path.read_text(encoding='utf-8'));assert state['signature']==sig
    else:state=dict(signature=sig,batches=[],complete=False)
    start=time.perf_counter()
    with ProcessPoolExecutor(max_workers=8,initializer=init) as pool:
        for number,offset in enumerate(range(0,len(unique),500)):
            path=OUT/'batches'/f'part-{number:04d}.parquet'
            if number<len(state['batches']):
                assert sha(path)==state['batches'][number]['sha256'];continue
            records=list(unique.iloc[offset:offset+500].itertuples(index=True,name=None))
            rows_by_index={};futures={pool.submit(calculate,item):item[0] for item in records}
            for future in as_completed(futures):
                row,block=future.result();rows_by_index[futures[future]]=row
                if block:
                    ident=hashlib.sha256(row['model_smiles'].encode()).hexdigest()[:16]
                    (OUT/'large_structures'/f'{ident}.mol').write_text(block,encoding='utf-8')
                    row['oriented_structure_file']=f'large_structures/{ident}.mol'
                if len(rows_by_index)%100==0:
                    print('SIZE_PROGRESS',offset+len(rows_by_index),'/',len(unique),flush=True)
            rows=[rows_by_index[i] for i in sorted(rows_by_index)]
            frame=pd.DataFrame(rows);frame.to_parquet(path,index=False,compression='zstd')
            state['batches'].append(dict(file=path.name,rows=len(frame),failed=int((frame.status!='ok').sum()),sha256=sha(path)))
            write(state_path,state)
            print('SIZE_BATCH',number+1,'completed',offset+len(frame),'/',len(unique),'seconds',round(time.perf_counter()-start,1),'failed',int((frame.status!='ok').sum()),flush=True)
    sizes=pd.concat([pd.read_parquet(OUT/'batches'/b['file']) for b in state['batches']],ignore_index=True)
    joined=source[['chembl_id','source_row_number','model_smiles']].merge(sizes,on='model_smiles',validate='many_to_one',how='left',sort=False)
    assert len(joined)==14322 and joined.chembl_id.tolist()==source.chembl_id.tolist()
    joined.to_parquet(OUT/'candidate_size_distribution.parquet',index=False,compression='zstd')
    good=joined[joined.status=='ok'];failed=joined[joined.status!='ok']
    oversized=good[~good.any_sampled_conformer_fits_22A.astype(bool)]
    oversized.to_csv(OUT/'not_fitting_22A_sampled_conformers.tsv',sep='\t',index=False,encoding='utf-8-sig')
    failed.to_csv(OUT/'geometry_failures.tsv',sep='\t',index=False,encoding='utf-8-sig')
    joined.sort_values('max_heavy_atom_length_A',ascending=False).head(20).to_csv(OUT/'longest_20.tsv',sep='\t',index=False,encoding='utf-8-sig')
    q=[0,.25,.5,.75,.9,.95,.99,1]
    summary=dict(rows=14322,unique_structures=len(unique),geometry_success=len(good),geometry_failures=len(failed),
        heavy_atom_quantiles={str(k):float(v) for k,v in joined.heavy_atoms.quantile(q).items()},
        length_quantiles_A={str(k):float(v) for k,v in good.max_heavy_atom_length_A.quantile(q).items()},
        min_cube_edge_quantiles_A={str(k):float(v) for k,v in good.min_sampled_cube_edge_A.quantile(q).items()},
        length_over_22A=int(good.length_over_22A.sum()),fits_in_some_sampled_conformer=int(good.any_sampled_conformer_fits_22A.sum()),
        does_not_fit_in_sampled_conformers=len(oversized),all_sampled_conformers_fit=int(good.all_sampled_conformers_fit_22A.sum()),
        zero_converged_forcefield_conformers=int((good.converged_conformers==0).sum()),
        largest_by_heavy_atoms=joined.sort_values('heavy_atoms',ascending=False).head(1).to_dict(orient='records'),
        longest=good.sort_values('max_heavy_atom_length_A',ascending=False).head(1).to_dict(orient='records'),
        fit_method='For each unconstrained ETKDG/MMFF or UFF conformer, test 64 fixed random rotations + identity + PCA; optimize difficult orientations with Powell. Include heavy-atom van der Waals radii in all three extents.',
        definition_of_length='Maximum heavy-atom center-to-center Euclidean distance, maximum over up to 3 generated conformers',
        limitations=['Finite conformer/orientation search, not the maximum over all chemically possible conformations',
            'No observed fit does not prove mathematical impossibility of fitting another conformation',
            'Geometric box fit does not imply pocket compatibility or sufficient translational/rotational search margin',
            'Van der Waals extent uses heavy-atom spheres; hydrogens not included in this geometric screen'],
        docked_candidates=0,elapsed_seconds=time.perf_counter()-start)
    # Missing optional columns in largest rows are serialized as null.
    summary=json.loads(json.dumps(summary,default=lambda x:bool(x) if isinstance(x,np.bool_) else str(x)))
    for name in ['largest_by_heavy_atoms','longest']:
        summary[name]=json.loads(pd.DataFrame(summary[name]).to_json(orient='records'))
    write(OUT/'summary.json',summary)
    state['complete']=True;write(state_path,state)
    print('SIZE_COMPLETE',json.dumps({k:v for k,v in summary.items() if k not in ['largest_by_heavy_atoms','longest']}),flush=True)

if __name__=='__main__':main()
