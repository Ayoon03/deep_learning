"""Stream CSV/TSV/ZIP through deployed JH2 models and max similarity to all 447 actives.

Run with original project Python; a persistent CUDA subprocess handles model inference.
Checkpoints allow resuming with the same input, filter and output arguments.
"""
import argparse,csv,io,json,os,sys,subprocess,time,zipfile,hashlib
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from rdkit import Chem,DataStructs,RDLogger
from model_features import normalize,features,GENERATOR
from enhancement_common import BASE,OUT,GPU_PYTHON,write,sha

REF_FPS=[];REF_IDS=[]
def init_worker():
    RDLogger.DisableLog('rdApp.*')
    with (OUT/'jh2_mixed_regression.csv').open(encoding='utf-8-sig') as f:
        for r in csv.DictReader(f):
            REF_FPS.append(GENERATOR.GetFingerprint(Chem.MolFromSmiles(r['model_smiles'])))
            REF_IDS.append(r['monomer_ids'])
def calculate(record):
    number,cid,smi=record
    r=dict(row_number=number,id=cid,smiles=smi,status='ok',error='')
    try:
        canonical=normalize(smi);x=features([canonical])[0]
        fp=GENERATOR.GetFingerprint(Chem.MolFromSmiles(canonical))
        sim=DataStructs.BulkTanimotoSimilarity(fp,REF_FPS);near=int(np.argmax(sim))
        r.update(model_smiles=canonical,max_Tanimoto_all_447=sim[near],nearest_active_monomer_ids=REF_IDS[near])
        return r,x
    except Exception as exc:
        r.update(status='error',error=type(exc).__name__+': '+str(exc));return r,None
def input_rows(path):
    if path.suffix.lower()=='.zip':
        with zipfile.ZipFile(path) as z:
            names=[n for n in z.namelist() if n.endswith(('.txt','.tsv','.csv'))]
            assert len(names)==1
            with z.open(names[0]) as f:
                yield from csv.DictReader(io.TextIOWrapper(f,encoding='utf-8-sig'),delimiter=',' if names[0].endswith('.csv') else '\t')
    else:
        with path.open(encoding='utf-8-sig',newline='') as f:
            yield from csv.DictReader(f,delimiter=',' if path.suffix.lower()=='.csv' else '\t')
def main():
    p=argparse.ArgumentParser();p.add_argument('--input',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--filter-status');p.add_argument('--limit',type=int);p.add_argument('--workers',type=int,default=6)
    p.add_argument('--chunk-size',type=int,default=2048);p.add_argument('--resume',action='store_true');a=p.parse_args()
    a.input=a.input.resolve();a.output=a.output.resolve();a.output.parent.mkdir(parents=True,exist_ok=True)
    work=a.output.parent/(a.output.stem+'_work');work.mkdir(exist_ok=True)
    statepath=a.output.with_suffix('.state.json');manifest=OUT/'production/model_manifest.json'
    signature=dict(input=str(a.input),input_sha256=sha(a.input),model_manifest_sha256=sha(manifest),filter_status=a.filter_status,limit=a.limit)
    state=dict(last_input_row=0,rows_written=0,errors=0,output_bytes=0,signature=signature,complete=False)
    if a.resume and statepath.exists():
        state=json.loads(statepath.read_text(encoding='utf-8'));assert state['signature']==signature,'Resume inputs/model/filter changed'
        if state['complete']:print('ALREADY_COMPLETE',state['rows_written']);return
        with a.output.open('r+b') as f:f.truncate(state['output_bytes'])
    elif a.output.exists(): raise FileExistsError('Output exists: use --resume or another output path')
    fields=['row_number','id','smiles','model_smiles','jh2_mixed_classifier_score','jh2_wt_classifier_score',
            'max_Tanimoto_all_447','nearest_active_monomer_ids','status','error']
    if not state['output_bytes']:
        with a.output.open('w',encoding='utf-8',newline='') as f:csv.DictWriter(f,fieldnames=fields).writeheader()
    server=subprocess.Popen([GPU_PYTHON,'-u',str(BASE/'screening_gpu_server.py'),str(OUT/'production')],
        stdin=subprocess.PIPE,stdout=subprocess.PIPE,stderr=subprocess.PIPE,text=True,encoding='utf-8',
        creationflags=getattr(subprocess,'CREATE_NO_WINDOW',0))
    ready=server.stdout.readline()
    if not ready: raise RuntimeError(server.stderr.read())
    gpu=json.loads(ready); print('GPU',gpu['GPU'],flush=True)
    start=time.time();chunk=[]
    def commit(pool,records):
        results=list(pool.map(calculate,records,chunksize=24));valid=[x for _,x in results if x is not None]
        predictions=None
        if valid:
            np.save(work/'features.npy',np.asarray(valid,dtype=np.float32))
            server.stdin.write(json.dumps(dict(features=str(work/'features.npy'),output=str(work/'predictions.npz')))+'\n');server.stdin.flush()
            response=server.stdout.readline()
            if not response: raise RuntimeError(server.stderr.read())
            assert json.loads(response)['ok'];predictions=np.load(work/'predictions.npz');j=0
        with a.output.open('a',encoding='utf-8',newline='') as f:
            writer=csv.DictWriter(f,fieldnames=fields)
            for row,x in results:
                if x is not None:
                    row['jh2_mixed_classifier_score']=float(predictions['jh2_mixed_classifier'][j])
                    row['jh2_wt_classifier_score']=float(predictions['jh2_wt_classifier'][j]);j+=1
                else:state['errors']+=1
                writer.writerow(row)
            f.flush();os.fsync(f.fileno())
        if predictions is not None:predictions.close()
        state.update(last_input_row=records[-1][0],rows_written=state['rows_written']+len(records),output_bytes=a.output.stat().st_size)
        temp=statepath.with_suffix('.tmp');write(temp,state);os.replace(temp,statepath)
        print('SCORED',state['rows_written'],'errors',state['errors'],'seconds',round(time.time()-start,1),flush=True)
    try:
        with ProcessPoolExecutor(max_workers=a.workers,initializer=init_worker) as pool:
            selected=0
            for number,row in enumerate(input_rows(a.input),1):
                if a.filter_status and row.get('status')!=a.filter_status:continue
                selected+=1
                if a.limit and selected>a.limit:break
                if number<=state['last_input_row']:continue
                cid=row.get('chembl_id') or row.get('id') or row.get('name') or str(number)
                smi=row.get('smiles') or row.get('canonical_smiles') or row.get('model_smiles')
                chunk.append((number,cid,smi))
                if len(chunk)>=a.chunk_size:commit(pool,chunk);chunk=[]
            if chunk:commit(pool,chunk)
        state['complete']=True;state['GPU']=gpu;state['output_sha256']=sha(a.output);write(statepath,state)
    finally:
        if server.poll() is None:
            server.stdin.write('{"stop":true}\n');server.stdin.flush();server.wait(timeout=30)
    print('COMPLETE',a.output,state['rows_written'],flush=True)

if __name__=='__main__':main()
