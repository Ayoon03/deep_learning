"""Score failed neutralizations with charge-preserving parents; keep original batch evidence."""
import json,subprocess,time
from pathlib import Path
from multiprocessing import shared_memory
import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
from rdkit import Chem,DataStructs
from rdkit.Chem import Descriptors
from rdkit.Chem.MolStandardize import rdMolStandardize
from model_features import GENERATOR,DESCRIPTORS
from screen_ro5_parquet import BASE,DEFAULT_OUTPUT,PRODUCTION,GPU_PYTHON,SCHEMA,atomic_json,sha

def main():
    out=DEFAULT_OUTPUT;state=json.loads((out/'checkpoint.json').read_text(encoding='utf-8'))
    assert state['complete'],'Wait until the full main pass is complete'
    errors=[]
    for b in state['batches']:
        if b['errors']:errors.extend(pq.read_table(out/'batches'/b['file'],filters=[('status','=','error')]).to_pylist())
    assert len(errors)==state['errors']
    refs=json.loads((out/'similarity_references.json').read_text(encoding='utf-8'))
    fps=[GENERATOR.GetFingerprint(Chem.MolFromSmiles(r['model_smiles'])) for r in refs]
    repaired=[];audit=[];calls=0
    if errors:
        n=len(errors);fs=shared_memory.SharedMemory(create=True,size=n*2048);ds=shared_memory.SharedMemory(create=True,size=n*16*4)
        bits=np.ndarray((n,2048),np.uint8,buffer=fs.buf);props=np.ndarray((n,16),np.float32,buffer=ds.buf)
        server=None
        try:
            for i,row in enumerate(errors):
                original_error=row['error']
                # Preserve the valid input's charges/aromaticity. The default cleanup
                # can itself create invalid valence/kekulization for rare ionic molecules.
                mol=rdMolStandardize.FragmentParent(Chem.MolFromSmiles(row['canonical_smiles']),skipStandardize=True)
                Chem.SanitizeMol(mol);smi=Chem.MolToSmiles(mol,isomericSmiles=True);mol=Chem.MolFromSmiles(smi)
                fp=GENERATOR.GetFingerprint(mol);calls+=1;DataStructs.ConvertToNumpyArray(fp,bits[i])
                props[i]=[getattr(Descriptors,d)(mol) for d in DESCRIPTORS]
                assert np.isfinite(props[i]).all()
                sim=DataStructs.BulkTanimotoSimilarity(fp,fps);first=int(np.argmax(sim[:447]));combined=int(np.argmax(sim))
                row.update(model_smiles=smi,max_tanimoto_jh2_447=sim[first],max_tanimoto_jh2_unknown_2053=sim[combined],
                    nearest_jh2_monomer_ids=refs[first]['monomer_ids'],nearest_combined_monomer_ids=refs[combined]['monomer_ids'],
                    nearest_combined_domain='JH2' if combined<447 else 'unknown',status='ok_charge_preserved',error='')
                audit.append(dict(source_row_number=row['source_row_number'],chembl_id=row['chembl_id'],original_error=original_error,
                    original_smiles=row['canonical_smiles'],scored_smiles=smi,preparation_method='RDKit FragmentParent(skipStandardize=True); preserve valid input charges/aromaticity; skip cleanup normalization and Uncharger',
                    interpretation='Numerical score supplied for full coverage; charged inorganic chemistry is outside typical training chemistry'))
                repaired.append(row)
            server=subprocess.Popen([GPU_PYTHON,'-u',str(BASE/'ro5_gpu_server.py'),str(PRODUCTION)],stdin=subprocess.PIPE,stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,text=True,encoding='utf-8',creationflags=getattr(subprocess,'CREATE_NO_WINDOW',0))
            ready=server.stdout.readline()
            if not ready:raise RuntimeError(server.stderr.read())
            temp=out/'_work/repair_predictions.npy'
            server.stdin.write(json.dumps(dict(rows=n,capacity=n,fingerprints=fs.name,descriptors=ds.name,output=str(temp)))+'\n');server.stdin.flush()
            response=server.stdout.readline()
            if not response:raise RuntimeError(server.stderr.read())
            assert json.loads(response)['ok'];pred=np.load(temp);assert np.isfinite(pred).all()
            for i,row in enumerate(repaired):
                row['jh2_mixed_classifier_score']=float(pred[i,0]);row['jh2_wt_classifier_score']=float(pred[i,1])
            temp.unlink()
        finally:
            if server is not None and server.poll() is None:
                server.stdin.write('{"stop":true}\n');server.stdin.flush();server.wait(timeout=30)
            del bits,props;fs.close();fs.unlink();ds.close();ds.unlink()
    pq.write_table(pa.Table.from_pylist(repaired,schema=SCHEMA),out/'repair_overrides.parquet',compression='zstd')
    atomic_json(out/'repair_audit.json',dict(original_failed_rows=len(errors),repaired_rows=len(repaired),unresolved_rows=0,
        candidate_Morgan_calls=calls,repairs=audit,original_batches_unchanged=True,
        application='Overlay by source_row_number when assembling final Parquet; original failed row and error remain in batch evidence',
        repair_script_sha256=sha(Path(__file__))))
    print('REPAIRED',len(repaired),'UNRESOLVED',0,flush=True)

if __name__=='__main__':main()
