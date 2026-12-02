"""All Ro5-pass molecules, one Morgan fingerprint each, bounded RAM, atomic Parquet batches.

Benchmark: python screen_ro5_parquet.py --max-batches 1
Continue:  python screen_ro5_parquet.py
The first benchmark batch is retained as part of the full dataset.
"""
import argparse,csv,json,os,sys,time,subprocess,datetime,hashlib,gc
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
from multiprocessing import shared_memory
import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
import psutil
from rdkit import Chem,DataStructs,RDLogger,rdBase
from rdkit.Chem import Descriptors
from model_features import normalize,GENERATOR,DESCRIPTORS

BASE=Path(__file__).resolve().parent
DEFAULT_OUTPUT=BASE/'full_ro5_screen'
SOURCE=BASE.parent/'screen_full/audit_full.csv'
PRODUCTION=BASE/'enhancement/production'
GPU_PYTHON='C:/Users/DS/miniconda3/envs/reinvent4/python.exe'
SHM=[];BITS=None;PROPS=None;REFS=[];IDS=[];N_JH2=447

def sha(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as f:
        for block in iter(lambda:f.read(4*1024*1024),b''):h.update(block)
    return h.hexdigest()
def atomic_json(path,value):
    temp=path.with_suffix(path.suffix+'.tmp')
    with temp.open('w',encoding='utf-8') as f:
        json.dump(value,f,indent=2,ensure_ascii=False,allow_nan=False);f.flush();os.fsync(f.fileno())
    os.replace(temp,path)
def init_worker(fp_name,descriptor_name,capacity,reference_file):
    global BITS,PROPS,REFS,IDS
    RDLogger.DisableLog('rdApp.*')
    SHM.extend([shared_memory.SharedMemory(name=fp_name),shared_memory.SharedMemory(name=descriptor_name)])
    BITS=np.ndarray((capacity,2048),np.uint8,buffer=SHM[0].buf)
    PROPS=np.ndarray((capacity,16),np.float32,buffer=SHM[1].buf)
    with open(reference_file,encoding='utf-8') as f:references=json.load(f)
    for row in references:
        REFS.append(GENERATOR.GetFingerprint(Chem.MolFromSmiles(row['model_smiles'])))
        IDS.append(row['monomer_ids'])
def calculate_block(payload):
    start,records=payload; output=[];timings=np.zeros(4);fp_calls=0
    for local,record in enumerate(records):
        idx=start+local;source_row,cid,smi,scaffold=record
        result=dict(source_row_number=source_row,chembl_id=cid,canonical_smiles=smi,scaffold=scaffold,status='ok',error='')
        try:
            clock=time.perf_counter();normalized=normalize(smi);mol=Chem.MolFromSmiles(normalized)
            timings[0]+=time.perf_counter()-clock
            clock=time.perf_counter()
            fp=GENERATOR.GetFingerprint(mol);fp_calls+=1
            DataStructs.ConvertToNumpyArray(fp,BITS[idx])
            timings[1]+=time.perf_counter()-clock
            clock=time.perf_counter()
            desc=np.asarray([getattr(Descriptors,name)(mol) for name in DESCRIPTORS],np.float32)
            if not np.isfinite(desc).all():raise ValueError('non-finite descriptors')
            PROPS[idx]=desc;timings[2]+=time.perf_counter()-clock
            # One bulk comparison to 2053 references supplies BOTH requested maxima.
            clock=time.perf_counter();similarities=DataStructs.BulkTanimotoSimilarity(fp,REFS)
            first=int(np.argmax(similarities[:N_JH2]));combined=int(np.argmax(similarities))
            result.update(model_smiles=normalized,max_tanimoto_jh2_447=similarities[first],
              max_tanimoto_jh2_unknown_2053=similarities[combined],nearest_jh2_monomer_ids=IDS[first],
              nearest_combined_monomer_ids=IDS[combined],nearest_combined_domain='JH2' if combined<N_JH2 else 'unknown')
            timings[3]+=time.perf_counter()-clock
        except Exception as exc:
            PROPS[idx]=np.nan;result.update(status='error',error=type(exc).__name__+': '+str(exc))
        output.append(result)
    return start,output,timings.tolist(),fp_calls

SCHEMA=pa.schema([
    ('source_row_number',pa.int32()),('chembl_id',pa.string()),('canonical_smiles',pa.string()),
    ('model_smiles',pa.string()),('scaffold',pa.string()),
    ('jh2_mixed_classifier_score',pa.float32()),('jh2_wt_classifier_score',pa.float32()),
    ('max_tanimoto_jh2_447',pa.float32()),('max_tanimoto_jh2_unknown_2053',pa.float32()),
    ('nearest_jh2_monomer_ids',pa.string()),('nearest_combined_monomer_ids',pa.string()),
    ('nearest_combined_domain',pa.string()),('status',pa.string()),('error',pa.string())])

def references():
    with (BASE/'molecule_medians.csv').open(encoding='utf-8-sig') as f:rows=list(csv.DictReader(f))
    active=sorted([r for r in rows if r['domain']=='JH2'],key=lambda r:r['model_smiles'])
    unknown=sorted([r for r in rows if r['domain']=='unknown'],key=lambda r:r['model_smiles'])
    assert len(active)==447 and len(unknown)==1606
    chosen=active+unknown;assert len({r['model_smiles'] for r in chosen})==2053
    return [{k:r[k] for k in ['domain','model_smiles','monomer_ids']} for r in chosen]

def rss_tree():
    proc=psutil.Process();total=proc.memory_info().rss
    for child in proc.children(recursive=True):
        try:total+=child.memory_info().rss
        except psutil.Error:pass
    return total

def main():
    p=argparse.ArgumentParser();p.add_argument('--out',type=Path,default=DEFAULT_OUTPUT)
    p.add_argument('--batch-size',type=int,default=50000);p.add_argument('--workers',type=int,default=12)
    p.add_argument('--max-batches',type=int);args=p.parse_args();out=args.out.resolve();out.mkdir(parents=True,exist_ok=True)
    parts=out/'batches';parts.mkdir(exist_ok=True);work=out/'_work';work.mkdir(exist_ok=True)
    progress=json.loads((BASE.parent/'screen_full/progress.json').read_text())
    assert progress['complete'];expected=progress['counts']['passed']
    refs=references();reference_file=out/'similarity_references.json'
    reference_content=json.dumps(refs,sort_keys=True,ensure_ascii=False).encode('utf-8')
    signature=dict(source_sha256=sha(SOURCE),input_filter="status == 'passed' (Ro5 violations <= 1, unique structures; no PAINS exclusion)",
        expected_rows=expected,batch_size=args.batch_size,rdkit=rdBase.rdkitVersion,
        reference_sha256=hashlib.sha256(reference_content).hexdigest(),
        model_sha256={f:sha(PRODUCTION/f) for f in ['jh2_mixed_classifier_MLP.pt','jh2_wt_classifier_MLP.pt','jh2_mixed_classifier_scaler.json','jh2_wt_classifier_scaler.json']},
        code_sha256={f:sha(BASE/f) for f in ['screen_ro5_parquet.py','ro5_gpu_server.py','model_features.py']})
    statepath=out/'checkpoint.json'
    if statepath.exists():
        state=json.loads(statepath.read_text(encoding='utf-8'));assert state['signature']==signature,'Input/model/reference/code changed; cannot mix batches'
    else:
        state=dict(signature=signature,completed_rows=0,completed_batches=0,input_offset=0,errors=0,batches=[],complete=False,
                   started_utc=datetime.datetime.now(datetime.timezone.utc).isoformat())
        atomic_json(reference_file,refs);atomic_json(statepath,state)
    if state['complete']:print('ALREADY_COMPLETE',state['completed_rows'],flush=True);return
    # Recover a fully written batch sidecar if the process stopped before checkpoint promotion.
    while (parts/f"batch-{state['completed_batches']:06d}.json").exists():
        b=json.loads((parts/f"batch-{state['completed_batches']:06d}.json").read_text())
        assert b['start_offset']==state['input_offset'] and sha(parts/b['file'])==b['sha256']
        state['batches'].append(b);state['completed_rows']+=b['rows'];state['completed_batches']+=1
        state['input_offset']=b['end_offset'];state['errors']+=b['errors'];atomic_json(statepath,state)
    capacity=args.batch_size
    fs=shared_memory.SharedMemory(create=True,size=capacity*2048)
    ds=shared_memory.SharedMemory(create=True,size=capacity*16*4)
    bits=np.ndarray((capacity,2048),np.uint8,buffer=fs.buf);props=np.ndarray((capacity,16),np.float32,buffer=ds.buf)
    server=subprocess.Popen([GPU_PYTHON,'-u',str(BASE/'ro5_gpu_server.py'),str(PRODUCTION)],stdin=subprocess.PIPE,stdout=subprocess.PIPE,
           stderr=subprocess.PIPE,text=True,encoding='utf-8',creationflags=getattr(subprocess,'CREATE_NO_WINDOW',0))
    line=server.stdout.readline()
    if not line:raise RuntimeError(server.stderr.read())
    gpu=json.loads(line);atomic_json(out/'runtime.json',dict(GPU=gpu,workers=args.workers,batch_size=capacity,
           shared_feature_bytes=fs.size+ds.size,storage='Only scores/identifiers/scaffolds persisted; feature matrices exist only for the current batch',
           host_available_RAM_bytes=psutil.virtual_memory().available,pyarrow=pa.__version__))
    print('START',json.dumps(dict(expected=expected,already_done=state['completed_rows'],workers=args.workers,GPU=gpu['GPU'])),flush=True)
    run_batches=0
    try:
        with ProcessPoolExecutor(max_workers=args.workers,initializer=init_worker,initargs=(fs.name,ds.name,capacity,str(reference_file))) as pool, SOURCE.open('rb') as source:
            header=next(csv.reader([source.readline().decode('utf-8-sig')]));positions={name:header.index(name) for name in ['row_number','id','canonical_smiles','scaffold','status']}
            if state['input_offset']:source.seek(state['input_offset'])
            while state['completed_rows']<expected:
                start=time.perf_counter();start_offset=state['input_offset'];rows=[]
                while len(rows)<capacity:
                    line=source.readline()
                    if not line:break
                    values=next(csv.reader([line.decode('utf-8')]))
                    if values[positions['status']]!='passed':continue
                    rows.append((int(values[positions['row_number']]),values[positions['id']],values[positions['canonical_smiles']],values[positions['scaffold']]))
                end_offset=source.tell()
                if not rows:break
                input_seconds=time.perf_counter()-start;n=len(rows);props[:n]=np.nan
                metadata=[None]*n;timings=np.zeros(4);fp_calls=0;peak_rss=rss_tree();compute_start=time.perf_counter()
                tasks=[(i,rows[i:i+128]) for i in range(0,n,128)]
                for offset,results,elapsed,calls in pool.map(calculate_block,tasks,chunksize=1,buffersize=args.workers*3):
                    metadata[offset:offset+len(results)]=results;timings+=elapsed;fp_calls+=calls;peak_rss=max(peak_rss,rss_tree())
                feature_seconds=time.perf_counter()-compute_start
                request=dict(fingerprints=fs.name,descriptors=ds.name,capacity=capacity,rows=n,output=str(work/'predictions.npy'))
                server.stdin.write(json.dumps(request)+'\n');server.stdin.flush();response=server.stdout.readline()
                if not response:raise RuntimeError(server.stderr.read())
                inference=json.loads(response);assert inference['ok'];scores=np.load(work/'predictions.npy')
                errors=sum(r['status']!='ok' for r in metadata)
                for i,r in enumerate(metadata):
                    if r['status']=='ok':
                        assert np.isfinite(scores[i]).all()
                        r['jh2_mixed_classifier_score']=float(scores[i,0]);r['jh2_wt_classifier_score']=float(scores[i,1])
                        assert r['max_tanimoto_jh2_unknown_2053']>=r['max_tanimoto_jh2_447']
                write_start=time.perf_counter();number=state['completed_batches'];file=f'part-{number:06d}.parquet'
                table=pa.Table.from_pylist(metadata,schema=SCHEMA)
                path=parts/file;temp=parts/(file+'.tmp');pq.write_table(table,temp,compression='zstd',compression_level=3,row_group_size=10000)
                with temp.open('r+b') as handle:os.fsync(handle.fileno())
                os.replace(temp,path);peak_rss=max(peak_rss,rss_tree())
                batch=dict(batch=number,file=file,rows=n,errors=errors,start_offset=start_offset,end_offset=end_offset,
                    first_source_row=rows[0][0],last_source_row=rows[-1][0],sha256=sha(path),bytes=path.stat().st_size,
                    wall_seconds=time.perf_counter()-start,input_seconds=input_seconds,feature_seconds=feature_seconds,
                    GPU_seconds=inference['seconds'],parquet_seconds=time.perf_counter()-write_start,
                    worker_seconds=dict(zip(['normalization','Morgan_once','properties','Tanimoto_2053_once'],timings.tolist())),
                    candidate_Morgan_generation_calls=fp_calls,peak_process_tree_RSS_bytes=peak_rss,
                    peak_cuda_allocated_bytes=inference['peak_cuda_allocated_bytes'],completed_utc=datetime.datetime.now(datetime.timezone.utc).isoformat())
                atomic_json(parts/f'batch-{number:06d}.json',batch)
                state['batches'].append(batch);state['completed_rows']+=n;state['completed_batches']+=1
                state['input_offset']=end_offset;state['errors']+=errors;state['complete']=state['completed_rows']==expected
                atomic_json(statepath,state);run_batches+=1
                print('BATCH',number,'ROWS',state['completed_rows'],'/',expected,'SECONDS',round(batch['wall_seconds'],2),'ERRORS',errors,'RSS_GiB',round(peak_rss/2**30,2),flush=True)
                if number==0:
                    rate=n/batch['wall_seconds'];atomic_json(out/'benchmark_50000.json',dict(batch,rows_per_second=rate,
                       estimated_total_seconds=expected/rate,estimated_remaining_seconds=(expected-n)/rate,
                       note='First 50000 retained as batch 0; startup and early structures may differ from later batches'))
                del metadata,rows,tasks,table,scores;gc.collect()
                if args.max_batches and run_batches>=args.max_batches:break
            if state['completed_rows']<expected and not (args.max_batches and run_batches>=args.max_batches):raise RuntimeError('Source ended before expected Ro5 row count')
        print('CHECKPOINT',state['completed_rows'],'COMPLETE',state['complete'],flush=True)
    finally:
        if server.poll() is None:
            server.stdin.write('{"stop":true}\n');server.stdin.flush();server.wait(timeout=30)
        del bits,props;fs.close();fs.unlink();ds.close();ds.unlink()
        prediction_file=work/'predictions.npy'
        if prediction_file.exists():prediction_file.unlink()

if __name__=='__main__':main()
