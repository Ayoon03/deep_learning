"""Audit an already-stopped docking run, preserving partial poses for manual resume."""
from common import *
from dock_tools import parse_output
import msvcrt,subprocess,time
import pandas as pd

def acquire(path):
    handle=path.open('a+b');handle.seek(0)
    if not handle.read(1):handle.write(b'0');handle.flush()
    for _ in range(60):
        try:handle.seek(0);msvcrt.locking(handle.fileno(),msvcrt.LK_NBLCK,1);return handle
        except OSError:time.sleep(1)
    raise RuntimeError(f'Worker still owns {path.name}; refuse to overwrite live status')

def main():
    container=json.loads(subprocess.check_output(['docker','inspect',CONTAINER],text=True))[0]
    assert container['Config']['Labels'].get('tyk2_docking_owner')=='experiment/docking_full'
    assert not container['State']['Running'],'Stop the authorized container before recording pause'
    locks=[acquire(BASE/name) for name in ['pipeline.lock','run.lock','monitor_recovery.lock']]
    try:
        state=read(BASE/'checkpoint.json');active=read(BASE/'active_job.json')
        folder=BASE/active['folder'];spec=read(folder/'job.json');hb=read(folder/'heartbeat.json')
        now=utc();stamp=datetime.datetime.now(datetime.timezone.utc).strftime('%Y%m%dT%H%M%S')
        archive=BASE/'pauses'/stamp;archive.mkdir(parents=True,exist_ok=True)
        for name in ['pipeline_status.json','progress.json','last_stop.json']:
            if (BASE/name).exists():(archive/name).write_bytes((BASE/name).read_bytes())
        if not (folder/'run.json').exists():
            write(folder/'run.json',dict(complete=True,exit_code=-999,timed_out=False,interrupted=True,manual_pause=True,
                gnina_seconds=hb['elapsed_seconds'],timing_is_lower_bound=True,input_count=spec['input_count'],
                started_utc=hb['started_utc'],completed_utc=now,
                reason='Explicit user-requested pause. Container stopped after host supervisor. Complete pose groups preserved; only unresolved molecules resume. Timing is last pre-stop heartbeat, not paused wall time.'))
        run=read(folder/'run.json')
        ids=[b.lstrip('\r\n').splitlines()[0] for b in sdf_records(folder/'input.sdf')]
        groups,errors=parse_output(folder/'poses.sdf',ids,spec['cnn'],exit_code=run['exit_code'])
        metrics=[{k:v for k,v in pose.items() if k!='block'} for rows in groups.values() for pose in rows]
        pd.DataFrame(metrics).to_parquet(archive/'retained_partial_pose_metrics.parquet',index=False,compression='zstd')
        for name,value in state['signature']['code_sha256'].items():assert sha(BASE/name)==value
        # Existing completed shards and all source inputs remain unmodified.
        manifest=read(BASE/'input_manifest.json')
        for rel,value in manifest['sources'].items():assert sha(EXP/rel)==value
        checkpoint_hash=sha(BASE/'checkpoint.json')
        summary=dict(status='paused_by_user',paused_utc=now,container_running=False,automatic_restart=False,
            resume_only_on_explicit_user_request=True,completed_shards=len(state['shards']),total_shards=state['total_shards'],
            confirmed_completed_units=state['completed_units'],confirmed_completed_IDs=state['completed_IDs'],
            total_units=state['total_units'],total_IDs=state['total_IDs'],
            confirmed_saved_poses=sum(r['poses'] for r in state['shards']),
            active_job=active['folder'],partial_reusable_structures=len(groups),partial_reusable_poses=len(metrics),
            unresolved_current_job_structures=len(ids)-len(groups),
            resolved_or_retained_units=state['completed_units']+len(groups),
            resolved_or_retained_percent=100*(state['completed_units']+len(groups))/state['total_units'],
            partial_errors=errors,checkpoint_sha256=checkpoint_hash,current_output_sha256=sha(folder/'poses.sdf'),
            source_and_core_code_hashes_unchanged=True,
            note='Progress excludes selected-benchmark structures outside committed shards. An interrupted incomplete pose group is recomputed, never treated as a permanent molecule failure. Complete groups will be reused on resume.',
            archive=str(archive.relative_to(BASE)))
        write(archive/'pause_audit.json',summary);write(BASE/'pause_checkpoint.json',summary)
        pipeline=read(BASE/'pipeline_status.json');pipeline.update(status='paused',paused_utc=now,
            reason='Explicit user request; resume only when instructed',automatic_restart=False)
        write(BASE/'pipeline_status.json',pipeline)
        write(BASE/'progress.json',dict(status='paused',confirmed_completed_units=state['completed_units'],
            total_units=state['total_units'],confirmed_completed_IDs=state['completed_IDs'],total_IDs=state['total_IDs'],
            completed_shards=len(state['shards']),total_shards=state['total_shards'],active_job=active['folder'],
            current_job_output_names_seen=len(groups),current_job_expected_inputs=len(ids),
            partial_reusable_poses=len(metrics),selected_mode=state['mode']['name'],updated_utc=now,automatic_restart=False))
        write(BASE/'monitor_recovery_status.json',dict(status='paused_by_user',updated_utc=now))
        if (BASE/'last_stop.json').exists():
            last=read(BASE/'last_stop.json');last.update(classification='intentional_user_pause',pause_audit=summary['archive'])
            write(BASE/'last_stop.json',last)
        (BASE/'PAUSED.md').write_text(
            f"# 사용자 요청으로 일시 중지\n\nUTC: {now}\n\n"
            f"완료 샤드 {len(state['shards'])}/{state['total_shards']}, 확정 {state['completed_units']:,}개 구조. "
            f"현재 샤드의 {len(groups):,}개 구조, {len(metrics):,}개 완전한 포즈도 보존했습니다.\n\n"
            "자동 재시작하지 않습니다. 사용자가 재개를 요청하면 launch.ps1로 이어서 실행합니다. "
            "완료된 샤드와 현재 샤드의 완전한 결과는 재사용하고 미해결 분자만 계산합니다. "
            "재개 후 monitor_recovery.py도 다시 실행해 진행 알림을 갱신합니다.\n",
            encoding='utf-8')
        from write_report import main as report
        report();print(json.dumps(summary),flush=True)
    finally:
        for handle in reversed(locks):handle.close()

if __name__=='__main__':main()
