"""Recover validated output and audit a monitoring-only checkpoint migration."""
from common import *
from dock_tools import parse_output
import ast,msvcrt,subprocess

ARCHIVE=BASE/'repairs'/'20261202_io_recovery'

def lock_file(name):
    handle=(BASE/name).open('a+b');handle.seek(0)
    if not handle.read(1):handle.write(b'0');handle.flush()
    handle.seek(0);msvcrt.locking(handle.fileno(),msvcrt.LK_NBLCK,1)
    return handle

def command_tree(path):
    tree=ast.parse(path.read_text(encoding='utf-8'))
    return [ast.dump(n.value,include_attributes=False) for n in ast.walk(tree)
        if isinstance(n,ast.Assign) and any(isinstance(t,ast.Name) and t.id=='cmd' for t in n.targets)]

def main():
    handles=[lock_file('pipeline.lock'),lock_file('run.lock')]
    try:
        top=subprocess.check_output(['docker','top',CONTAINER,'-eo','pid,comm,args'],text=True)
        assert not any(len(line.split())>1 and line.split()[1]=='gnina' for line in top.splitlines()),'A docking process is still running'
        state=read(BASE/'checkpoint.json');before=sha(BASE/'checkpoint.json')
        assert before==sha(ARCHIVE/'checkpoint.json')
        old=state['signature']['code_sha256']['container_job.py'];new=sha(BASE/'container_job.py')
        assert old==sha(ARCHIVE/'container_job.py')
        for name,value in state['signature']['code_sha256'].items():
            if name!='container_job.py':assert sha(BASE/name)==value
        assert command_tree(ARCHIVE/'container_job.py')==command_tree(BASE/'container_job.py')
        manifest=read(BASE/'input_manifest.json')
        assert all(sha(EXP/name)==value for name,value in manifest['sources'].items())
        for item in state['shards']:
            folder=BASE/'shards'/f"shard-{item['shard']:04d}"
            for name,value in item['files'].items():assert sha(folder/name)==value
        folder=BASE/'shards/shard-0020/attempt-000';hb=read(folder/'heartbeat.json');spec=read(folder/'job.json')
        ids=[b.lstrip('\r\n').splitlines()[0] for b in sdf_records(folder/'input.sdf')]
        groups,errors=parse_output(folder/'poses.sdf',ids,spec['cnn'],exit_code=-999)
        assert len(ids)==len(groups)==493 and not errors and all(len(rows)==9 for rows in groups.values())
        started=datetime.datetime.fromisoformat(hb['started_utc'])
        modified=datetime.datetime.fromtimestamp((folder/'poses.sdf').stat().st_mtime,datetime.timezone.utc)
        estimated_seconds=(modified-started).total_seconds()
        assert estimated_seconds>=hb['elapsed_seconds']
        assert not (folder/'run.json').exists()
        receipt=dict(complete=True,exit_code=-999,exit_code_known=False,timed_out=False,
            observer_failed=True,all_inputs_have_validated_complete_results=True,input_count=len(ids),
            output_ligand_names_seen=len(groups),complete_SDF_records=sum(map(len,groups.values())),
            gnina_seconds=estimated_seconds,timing_is_estimate=True,last_measured_gnina_seconds=hb['elapsed_seconds'],
            timing_method='Output last-write timestamp minus recorded GNINA start; observer failed before process exit, so elapsed time is estimated, not directly measured',
            started_utc=hb['started_utc'],output_last_write_utc=modified.isoformat(),recovered_utc=utc(),
            reason='Observer crashed on OSError errno 61 while reading progress. GNINA continued and all 493 inputs have 9 valid poses. No rerun of these molecules.',
            output_sha256=sha(folder/'poses.sdf'))
        write(folder/'run.json',receipt)
        state['signature']['code_sha256']['container_job.py']=new
        state['observer_io_fix_audit']='repairs/20261202_io_recovery/audit.json'
        write(BASE/'checkpoint.json',state)
        audit=dict(repaired_utc=utc(),cause='Transient Docker/Windows bind-mount OSError errno 61 in progress output reader',
            fix='Non-fatal progress reads/writes; retry transient write errors; persistent final-receipt failures remain visible',
            original_checkpoint_sha256=before,migrated_checkpoint_sha256=sha(BASE/'checkpoint.json'),
            changed_core_file='container_job.py',old_code_sha256=old,new_code_sha256=new,
            gnina_command_AST_unchanged=True,all_other_core_code_unchanged=True,source_inputs_unchanged=True,
            committed_shard_hashes_verified=len(state['shards']),recovered_structures=len(groups),
            recovered_poses=sum(map(len,groups.values())),recovered_output_sha256=sha(folder/'poses.sdf'),
            original_gnina_exit_status_known=False,one_job_timing_is_estimated=True,
            estimated_job_seconds=estimated_seconds,observer_error_injection_tests_passed=True,
            test_script_sha256=sha(BASE/'test_container_monitor.py'))
        write(ARCHIVE/'audit.json',audit);write(BASE/'repair_audit.json',audit)
        print(json.dumps(audit),flush=True)
    finally:
        for handle in reversed(handles):handle.close()

if __name__=='__main__':main()
