"""Selected-mode docking, 500-unit checkpoints, reusable poses, exact ID accounting."""
from common import *
from dock_tools import ensure_container,run_job,parse_output
import ctypes,msvcrt,subprocess,sys,threading,time,traceback,collections
import numpy as np,pandas as pd
from rdkit import rdBase

def acquire_lock():
    handle=(BASE/'run.lock').open('a+b');handle.seek(0)
    if not handle.read(1):handle.write(b'0');handle.flush()
    handle.seek(0);msvcrt.locking(handle.fileno(),msvcrt.LK_NBLCK,1)
    return handle

def monitor(stop):
    while not stop.wait(10):
        try:
            state=read(BASE/'checkpoint.json');active=read(BASE/'active_job.json') if (BASE/'active_job.json').exists() else {}
            hb={}
            if active.get('folder'):
                path=BASE/active['folder']/'heartbeat.json'
                if path.exists():hb=read(path)
            write(BASE/'progress.json',dict(status='docking',confirmed_completed_units=state['completed_units'],
                total_units=state['total_units'],confirmed_completed_IDs=state['completed_IDs'],total_IDs=state['total_IDs'],
                completed_shards=len(state['shards']),total_shards=state['total_shards'],
                active_job=active.get('folder'),current_job_output_names_seen=hb.get('output_ligand_names_seen',0),
                current_job_expected_inputs=hb.get('expected_inputs'),current_job_seconds=hb.get('elapsed_seconds'),
                selected_mode=state['mode']['name'],updated_utc=utc()))
        except (FileNotFoundError,ValueError,KeyError):pass

def error_tail(folder):
    path=folder/'console.log'
    if not path.exists():return 'No GNINA console log'
    lines=path.read_text(encoding='utf-8',errors='replace').splitlines()
    flagged=[x for x in lines if any(s in x.lower() for s in ['error','exception','unsupported','failed','cannot'])]
    return '\n'.join((flagged or lines[-12:])[-12:])[-2500:]

def main():
    lock=acquire_lock();ctypes.windll.kernel32.SetThreadExecutionState(0x80000001)
    selection=read(BASE/'mode_selection.json')
    if not selection['full_execution_allowed']:
        write(BASE/'progress.json',dict(status='stopped_no_mode_within_3_days',updated_utc=utc()));return
    mode={k:selection['selected'][k] for k in ['name','cnn','exhaustiveness']}
    manifest=read(BASE/'input_manifest.json')
    assert rdBase.rdkitVersion==manifest['RDKit'],'RDKit changed since ligand preparation; review before resume'
    for rel,value in manifest['sources'].items():assert sha(EXP/rel)==value,f'Input changed: {rel}'
    assert sha(BASE/'input_membership.parquet')==manifest['membership_sha256']
    assert sha(BASE/'docking_units.parquet')==manifest['units_sha256']
    ensure_container()
    if not (BASE/'preparation_results.parquet').exists():
        write(BASE/'progress.json',dict(status='preparing_all_ligands',total_units=manifest['unique_docking_structures'],updated_utc=utc()))
        subprocess.run([sys.executable,str(BASE/'prepare_ligands.py')],check=True,cwd=PROJECT)
    units=pd.read_parquet(BASE/'docking_units.parquet');preparation=pd.read_parquet(BASE/'preparation_results.parquet').set_index('dock_id')
    assert set(units.dock_id)==set(preparation.index)
    sample=pd.read_parquet(BASE/'benchmark/sample_100.parquet')
    benchmark_path=BASE/'benchmark'/mode['name']/'poses.sdf'
    assert sha(benchmark_path)==selection['selected']['output_sha256']
    benchmark,bad=parse_output(benchmark_path,sample.dock_id,mode['cnn'])
    assert len(benchmark)==100 and not bad
    signature=dict(input_manifest_sha256=sha(BASE/'input_manifest.json'),mode=mode,seed=SEED,CPU=CPU,num_modes=9,
        code_sha256={name:sha(BASE/name) for name in ['common.py','prepare_ligands.py','container_job.py','dock_tools.py','run_full.py']})
    checkpoint=BASE/'checkpoint.json'
    if checkpoint.exists():
        state=read(checkpoint);assert state['signature']==signature,'Refuse incompatible resume'
    else:
        state=dict(signature=signature,mode=mode,started_utc=utc(),total_units=len(units),total_IDs=manifest['union_IDs'],
            total_shards=int(units.shard.max())+1,completed_units=0,completed_IDs=0,shards=[],complete=False)
        write(checkpoint,state)
    stop=threading.Event();thread=threading.Thread(target=monitor,args=(stop,),daemon=True);thread.start()
    try:
        for shard_no,group in units.groupby('shard',sort=True):
            folder=BASE/'shards'/f'shard-{int(shard_no):04d}';folder.mkdir(exist_ok=True)
            if int(shard_no)<len(state['shards']):
                old=state['shards'][int(shard_no)]
                for name,value in old['files'].items():assert sha(folder/name)==value
                continue
            assert int(shard_no)==len(state['shards'])
            t=time.perf_counter();outcomes={};poses={};job_history=[]
            for row in group.itertuples():
                prep=preparation.loc[row.dock_id]
                if prep.status!='ok':
                    outcomes[row.dock_id]=dict(dock_id=row.dock_id,status='failed',failure_stage='preparation',error=prep.error,
                        num_poses=0,source='preparation',affinity=None,CNNscore=None,CNNaffinity=None)
                elif row.dock_id in benchmark:
                    poses[row.dock_id]=benchmark[row.dock_id]
                    first=poses[row.dock_id][0]
                    outcomes[row.dock_id]=dict(dock_id=row.dock_id,status='success',failure_stage='',error='',num_poses=len(poses[row.dock_id]),
                        source='selected_mode_benchmark_reused',**{k:first[k] for k in ['affinity','CNNscore','CNNaffinity']})
            expected=set(group.dock_id)

            def process_ids(ids,label,depth=0):
                if not ids:return
                job=folder/label;job.mkdir(exist_ok=True)
                path=job/'input.sdf'
                if not path.exists():
                    with path.open('w',encoding='utf-8') as handle:
                        for ident in ids:handle.write((BASE/'inputs'/f'{ident}.sdf').read_text(encoding='utf-8'))
                assert [b.lstrip('\r\n').splitlines()[0] for b in sdf_records(path)]==ids
                write(BASE/'active_job.json',dict(folder=str(job.relative_to(BASE)),shard=int(shard_no),input_count=len(ids),started_utc=utc()))
                timeout=min(43200,max(1800,selection['selected']['seconds_per_molecule']*len(ids)*6+300))
                run=run_job(job,path,mode,len(ids),timeout=timeout)
                found,parse_errors=parse_output(job/'poses.sdf',ids,mode['cnn'],exit_code=run['exit_code'])
                job_history.append(dict(folder=str(job.relative_to(BASE)),inputs=len(ids),success=len(found),exit_code=run['exit_code'],
                    seconds=run['gnina_seconds'],timed_out=run['timed_out'],output_sha256=sha(job/'poses.sdf') if (job/'poses.sdf').exists() else None))
                for ident,rows in found.items():
                    assert ident not in outcomes,'Never redock or double-register a resolved unit'
                    poses[ident]=rows;first=rows[0]
                    outcomes[ident]=dict(dock_id=ident,status='success',failure_stage='',error='',num_poses=len(rows),source=str(job.relative_to(BASE)),
                        **{k:first[k] for k in ['affinity','CNNscore','CNNaffinity']})
                remaining=[ident for ident in ids if ident not in found]
                if not remaining:return
                error=error_tail(job)
                # Infrastructure failures should not be mislabeled as thousands of molecule failures.
                if any(s in error.lower() for s in ['out of memory','cuda error','no cuda','driver version','connection refused']):
                    raise RuntimeError(f'Infrastructure/GPU failure in {job}: {error}')
                if len(ids)==1:
                    ident=ids[0]
                    details=next((e['error'] for e in parse_errors if e['dock_id']==ident),'GNINA returned no validated complete pose')
                    outcomes[ident]=dict(dock_id=ident,status='failed',failure_stage='docking',error=f"{details}; exit={run['exit_code']}; timeout={run['timed_out']}; {error}",
                        num_poses=0,source=str(job.relative_to(BASE)),affinity=None,CNNscore=None,CNNaffinity=None)
                    return
                midpoint=max(1,len(remaining)//2)
                process_ids(remaining[:midpoint],label+'_a',depth+1)
                process_ids(remaining[midpoint:],label+'_b',depth+1)

            pending=[ident for ident in group.dock_id if ident not in outcomes]
            process_ids(pending,'attempt-000')
            write(BASE/'active_job.json',dict(folder=None))
            assert set(outcomes)==expected
            metrics=[];record_index=0
            with (folder/'poses.tmp.sdf').open('w',encoding='utf-8') as handle:
                for ident in group.dock_id:
                    for pose in poses.get(ident,[]):
                        handle.write(pose['block'])
                        entry={k:v for k,v in pose.items() if k!='block'}
                        entry['original_pose_file']=entry['pose_file'];entry['original_record_index']=entry['sdf_record_index']
                        entry['pose_file']=str((folder/'poses.sdf').relative_to(BASE));entry['sdf_record_index']=record_index
                        metrics.append(entry);record_index+=1
            os.replace(folder/'poses.tmp.sdf',folder/'poses.sdf')
            result=pd.DataFrame([outcomes[i] for i in group.dock_id])
            result['shard']=int(shard_no)
            result.to_parquet(folder/'results.tmp.parquet',index=False,compression='zstd');os.replace(folder/'results.tmp.parquet',folder/'results.parquet')
            pd.DataFrame(metrics,columns=['dock_id','rank','affinity','CNNscore','CNNaffinity','sdf_record_index','pose_file','original_pose_file','original_record_index']).to_parquet(folder/'pose_metrics.parquet',index=False,compression='zstd')
            write(folder/'attempts.json',job_history)
            entry=dict(shard=int(shard_no),units=len(group),ID_rows=int(group.alias_count.sum()),success=int((result.status=='success').sum()),
                failed=int((result.status=='failed').sum()),poses=len(metrics),reused_benchmark_units=int((result.source=='selected_mode_benchmark_reused').sum()),
                gnina_seconds=sum(r['seconds'] for r in job_history),wall_seconds=time.perf_counter()-t,completed_utc=utc(),
                files={name:sha(folder/name) for name in ['results.parquet','pose_metrics.parquet','poses.sdf','attempts.json']})
            write(folder/'completion.json',entry)
            state['shards'].append(entry);state['completed_units']+=len(group);state['completed_IDs']+=entry['ID_rows'];write(checkpoint,state)
            print('SHARD_COMPLETE',json.dumps(entry),flush=True)
        unit_results=pd.concat([pd.read_parquet(BASE/'shards'/f"shard-{r['shard']:04d}"/'results.parquet') for r in state['shards']],ignore_index=True)
        all_poses=pd.concat([pd.read_parquet(BASE/'shards'/f"shard-{r['shard']:04d}"/'pose_metrics.parquet') for r in state['shards']],ignore_index=True)
        unit_results=units.merge(unit_results,on=['dock_id','shard'],validate='one_to_one',how='left')
        membership=pd.read_parquet(BASE/'input_membership.parquet')
        record_results=membership.merge(unit_results[['dock_id','status','failure_stage','error','num_poses','source','affinity','CNNscore','CNNaffinity']],on='dock_id',validate='many_to_one',how='left')
        expected_IDs=set(membership.chembl_id);success_IDs=set(record_results.loc[record_results.status=='success','chembl_id']);failed_IDs=set(record_results.loc[record_results.status=='failed','chembl_id'])
        assert expected_IDs==success_IDs|failed_IDs and not success_IDs&failed_IDs
        assert len(unit_results)==len(units) and unit_results.dock_id.is_unique and unit_results.status.notna().all()
        assert set(all_poses.dock_id)==set(unit_results.loc[unit_results.status=='success','dock_id'])
        assert not all_poses.duplicated(['dock_id','rank']).any()
        for name,frame in [('unit_results',unit_results),('all_pose_metrics',all_poses),('record_results',record_results),
            ('failed_molecules',record_results[record_results.status=='failed']),('top1_pose_metrics',all_poses[all_poses['rank']==1])]:
            frame.to_parquet(BASE/(name+'.parquet'),index=False,compression='zstd')
        with (BASE/'all_poses.sdf').open('wb') as output:
            for item in state['shards']:
                with (BASE/'shards'/f"shard-{item['shard']:04d}"/'poses.sdf').open('rb') as source:
                    for block in iter(lambda:source.read(1024*1024),b''):output.write(block)
        for rel,value in manifest['sources'].items():assert sha(EXP/rel)==value
        audit=dict(complete=True,input_IDs=len(expected_IDs),successful_IDs=len(success_IDs),failed_IDs=len(failed_IDs),
            unique_input_structures=len(units),successful_structures=int((unit_results.status=='success').sum()),failed_structures=int((unit_results.status=='failed').sum()),
            input_equals_success_union_failure=True,success_failure_disjoint=True,all_poses_retained=len(all_poses),
            maximum_requested_modes=9,mode=mode,selected_benchmark_reused=100,shards=len(state['shards']),
            input_hashes_unchanged=True,GNINA_seconds=sum(r['gnina_seconds'] for r in state['shards'])+selection['selected']['gnina_seconds'],
            outputs_sha256={name:sha(BASE/name) for name in ['unit_results.parquet','all_pose_metrics.parquet','record_results.parquet','all_poses.sdf']},completed_utc=utc())
        write(BASE/'completion_audit.json',audit);state['complete']=True;state['completed_utc']=utc();write(checkpoint,state)
    finally:
        stop.set();thread.join();lock.close();ctypes.windll.kernel32.SetThreadExecutionState(0x80000000)
    write(BASE/'progress.json',dict(status='docking_complete',completed_units=len(units),completed_IDs=len(expected_IDs),updated_utc=utc()))

if __name__=='__main__':
    try:main()
    except BaseException as exc:
        write(BASE/'last_stop.json',dict(exception=type(exc).__name__,reason=str(exc),traceback=traceback.format_exc(),updated_utc=utc()))
        write(BASE/'progress.json',dict(status='stopped',reason=str(exc),updated_utc=utc()))
        raise
