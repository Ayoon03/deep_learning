"""Bounded alternate distance-geometry attempts for failed size calculations, no docking."""
from concurrent.futures import ProcessPoolExecutor,as_completed
from pathlib import Path
import hashlib,json
import pandas as pd
from rdkit import Chem
from rdkit.Chem import AllChem
import analyze_candidate_sizes as sizes

OUT=sizes.OUT/'repairs'
ATTEMPT=0

def one_embed(mol,numConfs,params):
    global ATTEMPT
    ATTEMPT+=1
    mol.RemoveAllConformers();params.useRandomCoords=True;params.timeout=15;params.maxIterations=1000;params.numThreads=1
    if ATTEMPT>=2:
        params.useBasicKnowledge=False;params.useExpTorsionAnglePrefs=False
    try:cid=AllChem.EmbedMolecule(mol,params)
    except ValueError:return []
    return [cid] if cid>=0 else []

def init():
    sizes.init();sizes.AllChem.EmbedMultipleConfs=one_embed

def repair(payload):
    global ATTEMPT
    ATTEMPT=0
    record,block=sizes.calculate(payload)
    record['geometry_repair']='Single-conformer EmbedMolecule, random coordinates, 15-second timeout; retry with ETKDG basic knowledge/experimental torsion preferences disabled'
    record['repair_attempts']=ATTEMPT
    return record,block

def main():
    OUT.mkdir(exist_ok=True)
    state=json.loads((sizes.OUT/'checkpoint.json').read_text(encoding='utf-8'))
    parts=pd.concat([pd.read_parquet(sizes.OUT/'batches'/b['file']) for b in state['batches']],ignore_index=True)
    failed=parts[parts.status!='ok'];payload=[]
    for i,row in failed.iterrows():
        identifier=hashlib.sha256(row.model_smiles.encode()).hexdigest()[:16]
        if not (OUT/(identifier+'.json')).exists():payload.append((i,row.model_smiles))
    with ProcessPoolExecutor(max_workers=2,initializer=init) as pool:
        for record,block in pool.map(repair,payload):
            identifier=hashlib.sha256(record['model_smiles'].encode()).hexdigest()[:16]
            if block:
                (OUT/(identifier+'.mol')).write_text(block,encoding='utf-8')
                record['oriented_structure_file']='repairs/'+identifier+'.mol'
            (OUT/(identifier+'.json')).write_text(json.dumps(record,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')
            print('REPAIR',record['status'],record['heavy_atoms'],record.get('max_heavy_atom_length_A'),record.get('error'),flush=True)

if __name__=='__main__':main()
