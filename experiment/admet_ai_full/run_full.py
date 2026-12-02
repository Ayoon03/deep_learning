"""Resumable GPU ADMET inference; docking and benchmark gates precede execution."""
import os
for name in ['OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','NUMEXPR_NUM_THREADS','POLARS_MAX_THREADS']:
    os.environ[name]='4'
os.environ['TQDM_DISABLE']='1'
from common import *
import argparse,contextlib,gc,io,logging,msvcrt,sys,threading,time,traceback

def require_gates(full):
    scope=read(BASE/'execution_scope.json')
    if scope.get('docking_required') is not False or not scope.get('ADMET_full_authorized'):
        raise RuntimeError('ADMET-only execution scope must be explicitly recorded')
    if full:
        release=BASE/'benchmark_release.json'
        if not release.exists():raise RuntimeError('Run and report the first 50000 benchmark before continuing.')
        if not read(release).get('estimate_reported_to_user_utc'):raise RuntimeError('Benchmark estimate not yet reported')

def acquire_lock():
    handle=(BASE/'run.lock').open('a+b');handle.seek(0)
    if handle.read(1)==b'':handle.write(b'0');handle.flush()
    handle.seek(0)
    try:msvcrt.locking(handle.fileno(),msvcrt.LK_NBLCK,1)
    except OSError:raise RuntimeError('Another ADMET worker already holds run.lock')
    return handle

class Monitor:
    def __init__(self):
        import psutil
        self.proc=psutil.Process();self.peak=0;self.stop=threading.Event()
        self.thread=threading.Thread(target=self.watch,daemon=True)
    def sample(self):
        try:
            rss=self.proc.memory_info().rss+sum(p.memory_info().rss for p in self.proc.children(recursive=True))
            self.peak=max(self.peak,rss)
            return rss
        except Exception:return 0
    def watch(self):
        while not self.stop.wait(.25):self.sample()
    def __enter__(self):self.thread.start();self.sample();return self
    def __exit__(self,*args):self.stop.set();self.thread.join();self.sample()

def main():
    parser=argparse.ArgumentParser();parser.add_argument('--resume-full',action='store_true')
    args=parser.parse_args()
    require_gates(args.resume_full)
    lock=acquire_lock()
    limits=apply_cpu_and_ram_limits()
    # Large libraries are loaded only after enforcing the execution gates and RAM/CPU limits.
    import numpy as np
    import pandas as pd
    import pyarrow as pa
    import pyarrow.parquet as pq
    import torch
    from rdkit import Chem,RDLogger
    from admet_ai import ADMETModel
    from admet_ai.constants import DEFAULT_DRUGBANK_PATH,DEFAULT_MODELS_DIR
    torch.set_num_threads(4);torch.set_num_interop_threads(1)
    assert torch.cuda.is_available(),'GPU required; CPU fallback is prohibited'
    torch.cuda.set_per_process_memory_fraction(min(1.,3*GIB/torch.cuda.get_device_properties(0).total_memory))
    logging.getLogger('lightning.pytorch').setLevel(logging.ERROR)
    logging.getLogger('lightning.fabric').setLevel(logging.ERROR)
    RDLogger.DisableLog('rdApp.warning')
    manifest=read(BASE/'input_manifest.json')
    from importlib import metadata
    assert {name:metadata.version(name) for name in manifest['versions']}==manifest['versions'],'Installed versions changed'
    assert sha(SOURCE)==manifest['source_sha256']
    assert sha(DEFAULT_DRUGBANK_PATH)==manifest['bundled_drugbank_sha256']
    assert sha(SELECTED_REFERENCE)==manifest['drugbank_sha256']
    assert {str(p.relative_to(DEFAULT_MODELS_DIR)):sha(p) for p in sorted(DEFAULT_MODELS_DIR.rglob('*.pt'))}==manifest['models']
    code_hash={name:sha(BASE/name) for name in ['common.py','run_full.py']}
    signature=dict(manifest_sha256=sha(BASE/'input_manifest.json'),code_sha256=code_hash)
    checkpoint=BASE/'checkpoint.json'
    state=read(checkpoint) if checkpoint.exists() else dict(signature=signature,started_utc=utc(),batches=[],completed_rows=0,complete=False)
    assert state['signature']==signature,'Code/input changed; refuse to mix incompatible runs'
    endpoint_names=[r['endpoint'] for r in read(OLD/'endpoint_directions.json')]
    value_columns=endpoint_names+[e+'_drugbank_approved_percentile' for e in endpoint_names]
    reference=pd.read_csv(SELECTED_REFERENCE)
    sorted_ref={e:np.sort(reference[e].to_numpy(dtype=float)) for e in endpoint_names}

    class RankEquivalentModel(ADMETModel):
        def _add_drugbank_percentiles(self,preds,smiles):
            pct=pd.DataFrame({e+'_drugbank_approved_percentile':percentile_rank(sorted_ref[e],preds[e].to_numpy()) for e in preds},index=smiles)
            return pd.concat([preds,pct],axis=1)

    started=time.perf_counter();model_start=time.perf_counter()
    model=RankEquivalentModel(num_workers=0,drugbank_path=SELECTED_REFERENCE)
    assert model.device=='cuda'
    runtime=dict(started_utc=utc(),pid=os.getpid(),GPU=torch.cuda.get_device_name(0),CUDA=torch.version.cuda,
        limits=limits,torch_num_threads=torch.get_num_threads(),model_initialization_seconds=time.perf_counter()-model_start,
        model_device=model.device,CUDA_allocator_budget_bytes=3*GIB,signature=signature)
    write(BASE/'runtime.json',runtime)

    def predict_unique(smiles):
        if not smiles:return pd.DataFrame(columns=value_columns),{}
        valid=[];failures={}
        for smi in smiles:
            if not isinstance(smi,str) or Chem.MolFromSmiles(smi) is None:failures[smi]='invalid_smiles: RDKit could not parse/sanitize'
            else:valid.append(smi)
        if not valid:return pd.DataFrame(columns=value_columns),failures
        try:
            # Discard routine progress rendering; exceptions are preserved below per molecule.
            with contextlib.redirect_stdout(io.StringIO()),contextlib.redirect_stderr(io.StringIO()):
                predictions=model.predict(smiles=valid)
            assert predictions.index.is_unique
            predictions=predictions.reindex(columns=value_columns)
            for smi in valid:
                if smi not in predictions.index:failures[smi]='model_removed_input: input omitted by ADMET-AI'
                elif not np.isfinite(predictions.loc[smi].to_numpy(dtype=float)).all():failures[smi]='non_finite_prediction: one or more endpoints missing or non-finite'
            return predictions,failures
        except (MemoryError,torch.OutOfMemoryError):
            gc.collect();torch.cuda.empty_cache()
            if len(valid)==1:raise
        except Exception as exc:
            error=f'{type(exc).__name__}: {exc}'
            if any(s in error.lower() for s in ['cuda','device-side assert','driver','cublas','cudnn']):raise
            if len(valid)==1:
                failures[valid[0]]=error
                return pd.DataFrame(columns=value_columns),failures
        middle=len(valid)//2
        if middle==0:raise RuntimeError('Cannot isolate inference failure')
        left,le=predict_unique(valid[:middle]);right,re=predict_unique(valid[middle:])
        return pd.concat([left,right]),dict(failures,**le,**re)

    columns=['source_row_number','chembl_id','canonical_smiles','model_smiles','jh2_mixed_classifier_score','jh2_wt_classifier_score']
    source=pq.ParquetFile(SOURCE)
    with Monitor() as monitor:
        for batch_no,record_batch in enumerate(source.iter_batches(batch_size=BATCH_SIZE,columns=columns,use_threads=False)):
            if not args.resume_full and batch_no>=1:break
            batch_path=BASE/'batches'/f'part-{batch_no:06d}.parquet'
            if batch_no<len(state['batches']):
                previous=state['batches'][batch_no]
                assert sha(batch_path)==previous['sha256']
                continue
            if args.resume_full and batch_no==0:raise RuntimeError('Benchmark batch must be completed first')
            frame=record_batch.to_pandas();batch_start=time.perf_counter()
            identity=ordered_id_hash(frame)
            chunk_dir=BASE/'inflight'/f'part-{batch_no:06d}';chunk_dir.mkdir(exist_ok=True)
            torch.cuda.reset_peak_memory_stats();micro_records=[]
            for micro_no,offset in enumerate(range(0,len(frame),MICRO_SIZE)):
                subset=frame.iloc[offset:offset+MICRO_SIZE].reset_index(drop=True)
                out_path=chunk_dir/f'chunk-{micro_no:04d}.parquet';meta_path=out_path.with_suffix('.json')
                if meta_path.exists():
                    item=read(meta_path)
                    assert item['input_id_sha256']==ordered_id_hash(subset)
                    assert item['signature']==signature and sha(out_path)==item['sha256']
                    micro_records.append(item);continue
                torch.cuda.synchronize();t=time.perf_counter()
                unique=list(dict.fromkeys(subset.model_smiles.tolist()))
                preds,errors=predict_unique(unique)
                torch.cuda.synchronize();prediction_seconds=time.perf_counter()-t
                result=subset.copy()
                for col in value_columns:result[col]=result.model_smiles.map(preds[col]).astype('float64')
                result['admet_error']=result.model_smiles.map(errors).astype('object').fillna('')
                result['admet_status']=np.where(result.admet_error.eq(''),'ok','failed')
                assert len(result)==len(subset)
                assert np.isfinite(result.loc[result.admet_status.eq('ok'),value_columns].to_numpy()).all()
                result['admet_batch']=batch_no;result['admet_microbatch']=micro_no
                temp=out_path.with_suffix('.tmp.parquet')
                result.to_parquet(temp,index=False,compression='zstd');os.replace(temp,out_path)
                item=dict(batch=batch_no,microbatch=micro_no,rows=len(result),unique_structures=len(unique),
                    errors=int((result.admet_status!='ok').sum()),prediction_seconds=prediction_seconds,
                    total_seconds=time.perf_counter()-t,active_rows=int((result.jh2_mixed_classifier_score>=.1).sum()),
                    signature=signature,input_id_sha256=ordered_id_hash(subset),sha256=sha(out_path),completed_utc=utc())
                write(meta_path,item);micro_records.append(item)
                rss=monitor.sample()
                if monitor.peak>4*GIB:raise MemoryError('Observed process-tree resident memory exceeded 4 GiB')
                write(BASE/'progress.json',dict(status='running',batch=batch_no,rows_committed=state['completed_rows'],
                    rows_in_current_batch=offset+len(result),peak_process_tree_RSS_bytes=monitor.peak,
                    current_RSS_bytes=rss,elapsed_this_session_seconds=time.perf_counter()-started,updated_utc=utc()))
                if micro_no%10==0:print('PROGRESS',batch_no,offset+len(result),'/',len(frame),'RSS_GiB',round(rss/GIB,2),flush=True)
                del result,preds;gc.collect()
            assembly_start=time.perf_counter()
            temp=batch_path.with_suffix('.tmp.parquet');writer=None
            try:
                for micro_no in range(len(micro_records)):
                    table=pq.read_table(chunk_dir/f'chunk-{micro_no:04d}.parquet')
                    if writer is None:writer=pq.ParquetWriter(temp,table.schema,compression='zstd')
                    writer.write_table(table)
            finally:
                if writer is not None:writer.close()
            assert pq.ParquetFile(temp).metadata.num_rows==len(frame)
            assert ordered_id_hash(pq.read_table(temp,columns=['source_row_number','chembl_id']).to_pandas())==identity
            os.replace(temp,batch_path)
            item=dict(batch=batch_no,file=batch_path.name,rows=len(frame),errors=sum(r['errors'] for r in micro_records),
                input_id_sha256=identity,sha256=sha(batch_path),bytes=batch_path.stat().st_size,
                prediction_seconds=sum(r['prediction_seconds'] for r in micro_records),
                processing_seconds=sum(r['total_seconds'] for r in micro_records)+time.perf_counter()-assembly_start,
                batch_assembly_seconds=time.perf_counter()-assembly_start,
                current_attempt_wall_seconds=time.perf_counter()-batch_start,peak_process_tree_RSS_bytes=monitor.peak,
                peak_cuda_allocated_bytes=torch.cuda.max_memory_allocated(),peak_cuda_reserved_bytes=torch.cuda.max_memory_reserved(),completed_utc=utc())
            state['batches'].append(item);state['completed_rows']+=len(frame);write(checkpoint,state)
            write(batch_path.with_suffix('.json'),item)
            print('BATCH_DONE',json.dumps(item),flush=True)
            if batch_no==0:
                seconds=item['processing_seconds'];projected=seconds*EXPECTED_ROWS/len(frame)
                write(BASE/'benchmark_50000.json',dict(**item,model_initialization_seconds=runtime['model_initialization_seconds'],
                    projected_total_seconds=projected,projected_remaining_seconds=projected-seconds,
                    estimated_total_hours=projected/3600,notes='Measured first 50000 in original source order, including all predictions and failed rows; hardware contention and molecule size can vary. First batch reused on resume.'))
            del frame;gc.collect()
        if state['completed_rows']==EXPECTED_ROWS:
            write(BASE/'progress.json',dict(status='merging',rows_committed=EXPECTED_ROWS,updated_utc=utc()))
            merge_start=time.perf_counter()
            merged=BASE/'admet_ai_ro5_all.parquet';temp=merged.with_suffix('.tmp.parquet');writer=None;total=0
            try:
                for item in state['batches']:
                    path=BASE/'batches'/item['file'];assert sha(path)==item['sha256']
                    for chunk in pq.ParquetFile(path).iter_batches(batch_size=4096,use_threads=False):
                        table=pa.Table.from_batches([chunk])
                        if writer is None:writer=pq.ParquetWriter(temp,table.schema,compression='zstd')
                        writer.write_table(table);total+=len(table)
            finally:
                if writer is not None:writer.close()
            assert total==EXPECTED_ROWS and pq.ParquetFile(temp).metadata.num_rows==EXPECTED_ROWS
            os.replace(temp,merged)
            state.update(complete=True,merged_file=merged.name,merged_sha256=sha(merged),completed_utc=utc())
            write(checkpoint,state)
            write(BASE/'completion_audit.json',dict(complete=True,input_rows=EXPECTED_ROWS,output_rows=total,
                failed_rows=sum(r['errors'] for r in state['batches']),all_batch_ID_hashes_match_input=True,
                source_unchanged=sha(SOURCE)==manifest['source_sha256'],merged_sha256=state['merged_sha256'],
                prediction_seconds=sum(r['prediction_seconds'] for r in state['batches']),
                processing_seconds=sum(r['processing_seconds'] for r in state['batches']),
                peak_process_tree_RSS_bytes=max(r['peak_process_tree_RSS_bytes'] for r in state['batches']),
                final_merge_seconds=time.perf_counter()-merge_start,
                completed_utc=utc()))
            write(BASE/'progress.json',dict(status='complete',rows_committed=EXPECTED_ROWS,updated_utc=utc()))
        else:write(BASE/'progress.json',dict(status='benchmark_complete_waiting_for_estimate_report',rows_committed=state['completed_rows'],updated_utc=utc()))
    lock.close()

if __name__=='__main__':
    try:main()
    except BaseException as exc:
        write(BASE/'last_stop.json',dict(utc=utc(),exception=type(exc).__name__,reason=str(exc),traceback=traceback.format_exc()))
        raise
