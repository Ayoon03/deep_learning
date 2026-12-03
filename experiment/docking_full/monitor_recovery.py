"""Restore live progress without restarting docking or changing checkpoint signatures.

The original monitor stopped on a transient Windows PermissionError reading the
Docker-written heartbeat. Reads/writes here retry sharing violations. This helper
never changes a docking input, result, checkpoint, or running GNINA process.
"""
from pathlib import Path
import argparse,collections,datetime,json,msvcrt,os,time,traceback

BASE=Path(__file__).resolve().parent
_pose_cache={}
def utc():return datetime.datetime.now(datetime.timezone.utc)

def complete_pose_groups(path,exit_code):
    """Progress only: interrupted groups require all nine complete SDF records."""
    info=path.stat();key=(info.st_mtime_ns,info.st_size,exit_code)
    cached=_pose_cache.get(str(path))
    if cached and cached[0]==key:return cached[1]
    text=path.read_text(encoding='utf-8',errors='replace')
    counts=collections.Counter(b.strip().splitlines()[0] for b in text.split('$$$$')[:-1] if b.strip())
    result={name for name,count in counts.items() if count>=9 or exit_code==0}
    _pose_cache[str(path)]=(key,result)
    return result

def read_retry(path):
    last=None
    for attempt in range(8):
        try:return json.loads(Path(path).read_text(encoding='utf-8-sig'))
        except (OSError,ValueError) as exc:last=exc;time.sleep(.1*(attempt+1))
    raise last

def save_retry(path,obj):
    path=Path(path);tmp=path.with_name(path.name+f'.recovery-{os.getpid()}.tmp')
    text=json.dumps(obj,ensure_ascii=False,indent=2,allow_nan=False)
    last=None
    for attempt in range(8):
        try:
            tmp.write_text(text,encoding='utf-8');os.replace(tmp,path);return
        except OSError as exc:last=exc;time.sleep(.1*(attempt+1))
    raise last

def snapshot():
    pipeline=read_retry(BASE/'pipeline_status.json')
    if pipeline.get('status')!='running':return None
    state=read_retry(BASE/'checkpoint.json')
    if state.get('complete'):return None
    active=read_retry(BASE/'active_job.json');hb={}
    if active.get('folder'):
        try:hb=read_retry(BASE/active['folder']/'heartbeat.json')
        except FileNotFoundError:pass
    now=utc();shards=state['shards'];seen=hb.get('output_ligand_names_seen',0)
    # A shard already committed during the read sequence must not be counted twice.
    if active.get('shard',-1)<len(shards):seen=0
    retained=set()
    if active.get('folder') and active.get('shard',-1)>=len(shards):
        active_folder=BASE/active['folder']
        for output in active_folder.parent.glob('attempt-*/poses.sdf'):
            if output.parent==active_folder:continue
            receipt=output.parent/'run.json'
            if receipt.exists():
                try:retained.update(complete_pose_groups(output,read_retry(receipt).get('exit_code',-999)))
                except (OSError,ValueError):pass
    # Resumed subjobs contain only unresolved IDs, so prior valid groups are disjoint.
    estimated=min(state['total_units'],state['completed_units']+len(retained)+seen)
    age=(now-datetime.datetime.fromisoformat(hb['updated_utc'])).total_seconds() if hb.get('updated_utc') else None
    recent=shards[-5:]
    count=sum(r['success']-r.get('reused_benchmark_units',0) for r in recent)
    seconds_per=sum(r['gnina_seconds'] for r in recent)/count if count else None
    remaining=state['total_units']-estimated
    eta=remaining*seconds_per if seconds_per else None
    return dict(status='docking' if age is not None and age<120 else 'docking_heartbeat_stale',
        confirmed_completed_units=state['completed_units'],total_units=state['total_units'],
        confirmed_completed_IDs=state['completed_IDs'],total_IDs=state['total_IDs'],
        confirmed_successful_structures=sum(r['success'] for r in shards),
        confirmed_failed_structures=sum(r['failed'] for r in shards),
        confirmed_saved_poses=sum(r['poses'] for r in shards),
        completed_shards=len(shards),total_shards=state['total_shards'],active_job=active.get('folder'),
        current_job_output_names_seen=seen,current_job_expected_inputs=hb.get('expected_inputs'),
        current_job_seconds=hb.get('elapsed_seconds'),heartbeat_age_seconds=age,
        retained_current_shard_from_previous_attempts=len(retained),
        approx_processed_or_in_progress_units=estimated,approx_progress_percent=100*estimated/state['total_units'],
        recent_seconds_per_molecule=seconds_per,estimated_remaining_seconds=eta,
        estimated_completion_utc=(now+datetime.timedelta(seconds=eta)).isoformat() if eta else None,
        ETA_basis='Last 5 committed shards, excluding reused benchmark units; prior complete groups in resumed shard included; current output names are provisional; preparation failures/retries and molecular complexity affect estimate',
        selected_mode=state['mode']['name'],updated_utc=now.isoformat(),monitor='recovered_retrying_file_access')

def main():
    parser=argparse.ArgumentParser();parser.add_argument('--once',action='store_true');args=parser.parse_args()
    lock=(BASE/'monitor_recovery.lock').open('a+b');lock.seek(0)
    if not lock.read(1):lock.write(b'0');lock.flush()
    lock.seek(0)
    try:msvcrt.locking(lock.fileno(),msvcrt.LK_NBLCK,1)
    except OSError:return
    while True:
        try:
            value=snapshot()
            if value is None:break
            # Avoid overwriting final/summarizing status if the pipeline just changed.
            if read_retry(BASE/'pipeline_status.json').get('status')!='running':break
            save_retry(BASE/'progress.json',value)
            save_retry(BASE/'monitor_recovery_status.json',dict(status='watching',pid=os.getpid(),updated_utc=utc().isoformat(),
                reason='Original monitor thread stopped on transient PermissionError; docking/checkpoints unchanged'))
            if args.once:print(json.dumps(value));break
        except Exception as exc:
            try:save_retry(BASE/'monitor_recovery_status.json',dict(status='retrying',pid=os.getpid(),reason=str(exc),updated_utc=utc().isoformat()))
            except Exception:pass
            if args.once:raise
        time.sleep(10)
    lock.close()

if __name__=='__main__':main()
