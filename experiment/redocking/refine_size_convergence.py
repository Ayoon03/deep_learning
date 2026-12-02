"""Retry only MMFF size estimates with no converged conformer; never dock."""
from concurrent.futures import ProcessPoolExecutor
import hashlib,json
import pandas as pd
import analyze_candidate_sizes as sizes

OUT=sizes.OUT/'convergence_refinements'
ORIGINAL_MMFF=sizes.AllChem.MMFFOptimizeMoleculeConfs

def extended_mmff(mol,**kwargs):
    kwargs['maxIters']=10000
    return ORIGINAL_MMFF(mol,**kwargs)

def init():
    sizes.init()
    sizes.AllChem.MMFFOptimizeMoleculeConfs=extended_mmff

def main():
    OUT.mkdir(exist_ok=True)
    frame=pd.read_parquet(sizes.OUT/'candidate_size_distribution.parquet')
    selected=frame[(frame.status=='ok')&(frame.converged_conformers==0)&(frame.force_field=='MMFF94s')].drop_duplicates('model_smiles')
    payload=[]
    for i,row in selected.iterrows():
        ident=hashlib.sha256(row.model_smiles.encode()).hexdigest()[:16]
        if not (OUT/(ident+'.json')).exists():payload.append((i,row.model_smiles))
    with ProcessPoolExecutor(max_workers=4,initializer=init) as pool:
        for record,block in pool.map(sizes.calculate,payload):
            ident=hashlib.sha256(record['model_smiles'].encode()).hexdigest()[:16]
            record['geometry_repair']='Same seeded ETKDG conformer generation; extended MMFF94s optimization to maxIters=10000'
            if block:
                (OUT/(ident+'.mol')).write_text(block,encoding='utf-8')
                record['oriented_structure_file']='convergence_refinements/'+ident+'.mol'
            (OUT/(ident+'.json')).write_text(json.dumps(record,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')
            print('REFINE',record['status'],record['heavy_atoms'],record.get('converged_conformers'),record.get('max_heavy_atom_length_A'),flush=True)

if __name__=='__main__':main()
