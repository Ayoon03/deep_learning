"""Resumable Mol2Mol -> frozen scoring -> full ChEMBL novelty -> GNINA -> analysis.

Launch with original chemistry Python. Predictive models are immutable. No final
candidate is confirmed. Completed stages/shards are reused only with matching hashes.
"""
from pathlib import Path
import csv
import datetime
import hashlib
import json
import os
import subprocess
import sys
import threading
import time
import traceback
import msvcrt
import numpy as np
import pandas as pd
import psutil
from rdkit import Chem, RDLogger, rdBase
from configure_run import BASE, PROJECT, CHEM_PYTHON, GEN_PYTHON, DOCK_PYTHON, REINVENT, PRIOR, sha
from score_frozen import normalize, score_many, source_is_organic

RDLogger.DisableLog('rdApp.*')


def utc():
    return datetime.datetime.now(datetime.timezone.utc).isoformat()


def write(path, value):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temp = path.with_name(path.name+'.tmp')
    temp.write_text(json.dumps(value,indent=2,ensure_ascii=False,allow_nan=False),encoding='utf-8')
    os.replace(temp,path)


def parquet(frame,path):
    path=Path(path);temp=path.with_name(path.name+'.tmp')
    frame.to_parquet(temp,index=False,compression='zstd');os.replace(temp,path)


def progress(stage, **extra):
    value=dict(status='running', stage=stage, pid=os.getpid(), updated_utc=utc(), **extra)
    write(BASE/'progress.json',value)
    print(json.dumps(value,ensure_ascii=True),flush=True)


def execute(command, name, stage):
    path=BASE/'logs'/f'{name}.console.log'
    jobfile=BASE/'logs'/f'{name}.job.json'
    env=os.environ.copy()
    env.update(PYTHONUTF8='1',PYTHONIOENCODING='utf-8',OMP_NUM_THREADS='4',MKL_NUM_THREADS='4')
    started=time.perf_counter()
    command=[str(x) for x in command]
    def alive(record, key):
        pid=record.get(key+'_pid');created=record.get(key+'_created')
        if pid is None or created is None:return False
        try:return abs(psutil.Process(pid).create_time()-created)<.01
        except psutil.Error:return False
    old=json.loads(jobfile.read_text(encoding='utf-8')) if jobfile.exists() else None
    if old:
        assert old['command']==command, 'Existing child job command changed'
        if old.get('status')=='complete' and old.get('exit_code')==0:return old['seconds']
        if not alive(old,'wrapper') and alive(old,'child'):
            raise RuntimeError(f'Orphan active child for {name}; refusing duplicate. See {jobfile}')
    if old is None or not alive(old,'wrapper'):
        request=dict(command=command,cwd=str(PROJECT),log=str(path),status='requested',requested_utc=utc())
        write(jobfile,request)
        subprocess.Popen([str(CHEM_PYTHON),str(BASE/'job_runner.py'),str(jobfile)],cwd=PROJECT,env=env,
                         creationflags=getattr(subprocess,'CREATE_NO_WINDOW',0))
    while True:
        job=json.loads(jobfile.read_text(encoding='utf-8'))
        if job.get('status')=='complete':
            code=job['exit_code'];break
        if job.get('status')=='error':raise RuntimeError(f'Child wrapper failed: {job}')
        if time.perf_counter()-started>30 and not alive(job,'wrapper'):
            raise RuntimeError(f'Job wrapper disappeared for {name}; no duplicate launched')
        progress(stage,job=name,child_pid=job.get('child_pid'),elapsed_seconds=round(time.perf_counter()-started,1),log=str(path.relative_to(PROJECT)))
        time.sleep(15)
    if code:
        raise RuntimeError(f'{name} failed exit={code}; see {path}')
    return time.perf_counter()-started


def run_reinvent(job, kind):
    i=job['index']; sidecar=BASE/kind/f'complete-{i:03d}.json'
    output=Path(job['checkpoint'] if kind=='rl' else job['output'])
    signature=dict(config_sha256=sha(job['config']),seed=job['seed'])
    if sidecar.exists():
        prior=json.loads(sidecar.read_text(encoding='utf-8'))
        assert prior['signature']==signature and sha(output)==prior['output_sha256']
        return
    seconds=execute([REINVENT,'-s',job['seed'],'-l',BASE/'logs'/f'{kind}-{i:03d}.reinvent.log',job['config']],
                    f'{kind}-{i:03d}',kind)
    assert output.is_file() and output.stat().st_size>0, f'Missing {kind} output'
    if kind=='sampling':
        count=sum(1 for _ in csv.DictReader(output.open(encoding='utf-8-sig')))
        assert count==job['raw_attempts'], f'Sampling row conservation failure: {count}'
    write(sidecar,dict(signature=signature,output_sha256=sha(output),seconds=seconds,completed_utc=utc()))


def aggregate_raw(jobs, cap=20000):
    """Canonical parent unique pool; all invalid/duplicate raw occurrences retained."""
    seeds=pd.read_csv(BASE/'seed_structures.csv')
    parents={normalize(r.model_smiles):(r.candidate_label,r.chembl_id) for r in seeds.itertuples()}
    unique={};occurrences=[]
    for job in jobs:
        raw=pd.read_csv(job['output'],keep_default_na=False)
        for ordinal,row in enumerate(raw.to_dict('records')):
            entry=dict(sampling_round=job['index'],sampling_row=ordinal,raw_smiles=row.get('SMILES',''),
                       input_smiles=row.get('Input_SMILES',''),reinvent_smiles_state=str(row.get('SMILES_state','')),
                       generated_id='',smiles='',status='error',error='')
            try:
                parent=parents[normalize(entry['input_smiles'])]
                entry.update(parent_candidate_label=parent[0],parent_chembl_id=parent[1])
                m=Chem.MolFromSmiles(entry['raw_smiles'])
                if m is None or not m.GetNumHeavyAtoms():raise ValueError('invalid_or_empty_generated_SMILES')
                original_organic=bool(source_is_organic(entry['raw_smiles']))
                smi=normalize(m)
                gid='R4_'+hashlib.sha256(smi.encode()).hexdigest()[:16].upper()
                entry.update(generated_id=gid,smiles=smi,status='ok',source_is_organic=original_organic)
                if smi not in unique:
                    unique[smi]=dict(generated_id=gid,smiles=smi,parent_candidate_labels=set(),parent_chembl_ids=set(),source_occurrence_count=0,source_organic_occurrences=0,
                                     first_round=job['index'],first_row=ordinal)
                u=unique[smi];u['parent_candidate_labels'].add(parent[0]);u['parent_chembl_ids'].add(parent[1]);u['source_occurrence_count']+=1
                u['source_organic_occurrences']+=int(original_organic)
            except Exception as exc:
                entry['error']=type(exc).__name__+': '+str(exc)
            occurrences.append(entry)
    # Round-robin selection protects equal starting-parent opportunity without using scores.
    per_parent={label:[s for s,u in unique.items() if label in u['parent_candidate_labels']] for label in seeds.candidate_label}
    chosen=[];seen=set();positions={k:0 for k in per_parent}
    while len(chosen)<min(cap,len(unique)):
        for label,items in per_parent.items():
            while positions[label]<len(items) and items[positions[label]] in seen:positions[label]+=1
            if positions[label]<len(items) and len(chosen)<cap:
                s=items[positions[label]];positions[label]+=1;chosen.append(s);seen.add(s)
    rows=[]
    for smi in chosen:
        row=unique[smi].copy()
        row['parent_candidate_labels']=json.dumps(sorted(row['parent_candidate_labels']))
        row['parent_chembl_ids']=json.dumps(sorted(row['parent_chembl_ids']))
        rows.append(row)
    frame=pd.DataFrame(rows)
    occ=pd.DataFrame(occurrences)
    occ['included_in_generation_pool']=occ.generated_id.isin(frame.generated_id) if len(frame) else False
    return frame,occ,len(unique)


def score_pool(pool):
    pieces=[]
    for start in range(0,len(pool),1000):
        part=BASE/'scoring'/f'part-{start//1000:04d}.parquet';meta=part.with_suffix('.json')
        block=pool.iloc[start:start+1000]
        signature=dict(pool_sha256=sha(BASE/'generated_unique.parquet'),start=start,n=len(block),scorer_sha256=sha(BASE/'score_frozen.py'))
        if meta.exists():
            saved=json.loads(meta.read_text(encoding='utf-8'))
            assert saved['signature']==signature and sha(part)==saved['sha256']
            result=pd.read_parquet(part)
        else:
            progress('scoring',completed_rows=start,total_rows=len(pool))
            scored=pd.DataFrame(score_many(block.smiles.tolist()))
            assert scored.smiles.tolist()==block.smiles.tolist()
            scored=scored.drop(columns=['raw_smiles','smiles'])
            result=pd.concat([block.reset_index(drop=True),scored],axis=1)
            result['keep_organic']=result.keep_organic & result.source_organic_occurrences.gt(0)
            # Use JSON strings for stable exchange across Arrow versions and empty lists.
            result['PAINS_patterns']=result.PAINS_patterns.map(json.dumps)
            parquet(result,part);write(meta,dict(signature=signature,sha256=sha(part),completed_utc=utc()))
        pieces.append(result)
    out=pd.concat(pieces,ignore_index=True)
    assert out.generated_id.is_unique
    parquet(out,BASE/'generated_scored.parquet')
    return out


def main():
    lock=(BASE/'pipeline.lock').open('a+b')
    if lock.seek(0,2)==0:lock.write(b'0');lock.flush()
    lock.seek(0)
    try:msvcrt.locking(lock.fileno(),msvcrt.LK_NBLCK,1)
    except OSError:
        print('ALREADY_RUNNING',flush=True);return
    keep_awake=False
    try:
        import ctypes
        keep_awake=bool(ctypes.windll.kernel32.SetThreadExecutionState(0x80000001))
        assert rdBase.rdkitVersion=='2026.03.6', 'Use original C:/Python314 chemistry environment'
        policy=json.loads((BASE/'run_policy.json').read_text(encoding='utf-8'))
        for name,expected in policy['source_sha256'].items():assert sha(PROJECT/name)==expected, name+' changed'
        assert PRIOR.is_file(), 'Conditional prior not available; generation has not started'
        assert hashlib.md5(PRIOR.read_bytes()).hexdigest()==policy['prior_expected_md5']
        assert json.loads((BASE/'smoke_validation.json').read_text())['passed'], 'Sampling and RL smoke tests must pass before full launch'
        source_files=sorted(BASE.glob('*.py'))+sorted((BASE/'configs').glob('*.toml'))+[
            BASE/'run_policy.json',BASE/'seeds.smi',BASE/'seed_structures.csv',BASE/'priors/prior_manifest.json']
        signature={str(p.relative_to(BASE)):sha(p) for p in source_files}
        manifest=BASE/'pipeline_signature.json'
        if manifest.exists():assert json.loads(manifest.read_text())==signature, 'Pipeline code/config changed; review before resuming'
        else:write(manifest,signature)
        for job in policy['rl_jobs']:run_reinvent(job,'rl')
        used=[];pool=None
        for job in policy['sampling_jobs']:
            run_reinvent(job,'sampling');used.append(job)
            pool,occ,unique_count=aggregate_raw(used,policy['target_unique_valid_structures'])
            progress('sampling_pool',raw_attempts=len(occ),valid_unique=unique_count,target=policy['target_unique_valid_structures'],rounds=len(used))
            if unique_count>=policy['target_unique_valid_structures']:break
        assert pool is not None and len(pool)>=policy['minimum_target_unique_valid_structures'], 'Fewer than10000 unique valid structures within100000 attempts; no relaxed filter'
        parquet(pool,BASE/'generated_unique.parquet')
        parquet(occ,BASE/'sampling_occurrences.parquet')
        scored=score_pool(pool)
        progress('chembl_novelty',query_structures=len(scored),reference_rows=2897819)
        from check_chembl_novelty import annotate
        annotated,novelty_audit=annotate(scored,root=PROJECT,output_dir=BASE/'novelty',workers=8,batch_size=25000)
        parquet(annotated,BASE/'generated_novelty.parquet')
        filters={
            'valid_score':annotated.status.eq('ok'),
            'activity':annotated.jh2_mixed_classifier_score.ge(.1),
            'Ro5':annotated.ro5_violations.le(1),
            'organic':annotated.keep_organic.astype(bool),
            'PAINS':annotated.pains_free.eq(1),
            'ChEMBL37_novel':annotated.chembl37_novel_structure.astype(bool)}
        mask=np.ones(len(annotated),bool);counts=[]
        for name,criterion in filters.items():
            before=int(mask.sum());mask&=criterion.to_numpy();counts.append(dict(stage=name,before=before,remaining=int(mask.sum()),excluded=before-int(mask.sum())))
        filtered=annotated.loc[mask].copy()
        filtered=filtered.sort_values(['reward','jh2_mixed_classifier_score','sa_score','smiles'],ascending=[False,False,True,True]).reset_index(drop=True)
        filtered['ranking_position']=np.arange(1,len(filtered)+1)
        parquet(filtered,BASE/'generated_filtered.parquet')
        docking=filtered.head(1000).copy()
        parquet(docking,BASE/'docking_input.parquet');docking.to_csv(BASE/'docking_input.csv',index=False)
        write(BASE/'generation_audit.json',dict(completed_utc=utc(),raw_sampling_attempts=len(occ),raw_valid_occurrences=int(occ.status.eq('ok').sum()),
            unique_valid_before_target_cap=unique_count,unique_valid_target_pool=len(pool),filters=counts,
            eligible_n=len(filtered),docking_input_n=len(docking),docking_target_n=1000,shortfall=max(0,1000-len(docking)),
            predictive_model_retrained=False,generator_RL_steps=50,final_selection_confirmed=False,
            ranking=policy['selection']['ranking'],novelty_audit=str((BASE/'novelty/audit.json').relative_to(PROJECT))))
        if not len(docking):raise RuntimeError('No eligible novel structures; nothing docked; filters were not relaxed')
        progress('docking',selected_n=len(docking),expected_hours_reference=1.7*len(docking)/1000)
        execute([DOCK_PYTHON,BASE/'dock_generated.py'],'generated-docking','docking')
        execute([CHEM_PYTHON,BASE/'analyze_generated.py'],'generated-analysis','analysis')
        for name,expected in policy['source_sha256'].items():assert sha(PROJECT/name)==expected, name+' changed'
        state=dict(status='complete',completed_utc=utc(),generation_n=len(scored),eligible_n=len(filtered),docking_input_n=len(docking),
                   final_selection_confirmed=False,report='experiment/reinvent4_expansion/analysis/README.md',original_models_unchanged=True)
        write(BASE/'progress.json',state);write(BASE/'completion_audit.json',state)
        print('PIPELINE_COMPLETE',json.dumps(state),flush=True)
    except BaseException as exc:
        state=dict(status='stopped',updated_utc=utc(),reason=str(exc),traceback=traceback.format_exc(),final_selection_confirmed=False)
        write(BASE/'pipeline_error.json',state);write(BASE/'progress.json',state)
        raise
    finally:
        if keep_awake:
            import ctypes
            ctypes.windll.kernel32.SetThreadExecutionState(0x80000000)
        lock.close()


if __name__=='__main__':main()
