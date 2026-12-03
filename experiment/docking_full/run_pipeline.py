"""Background supervisor: dock/resume, audit, summarize, notify locally."""
from common import *
import ctypes,msvcrt,subprocess,sys,threading,time,traceback
from write_report import main as report

def notify(title,message,kind,seconds=12):
    stamp=datetime.datetime.now(datetime.timezone.utc).strftime('%Y%m%dT%H%M%S')
    payload=BASE/'logs'/f'notification-{stamp}-{kind}.json'
    write(payload,dict(title=title,message=message,kind=kind,seconds=seconds,requested_utc=utc()))
    result=subprocess.run(['powershell.exe','-NoProfile','-ExecutionPolicy','Bypass','-WindowStyle','Hidden',
        '-File',str(BASE/'notification.ps1'),'-Payload',str(payload)],capture_output=True,text=True)
    write(BASE/'notification_status.json',dict(kind=kind,requested_utc=utc(),returncode=result.returncode,payload=str(payload),
        stderr=result.stderr[-1000:],channel='Local Windows popup; no chat messages sent'))

def watch(stop):
    next_notice=time.monotonic()+3600
    while not stop.wait(30):
        try:
            progress=read(BASE/'progress.json') if (BASE/'progress.json').exists() else {}
            report()
            if time.monotonic()>=next_notice:
                stage=progress.get('status','starting')
                if stage=='preparing_all_ligands':
                    prep=read(BASE/'preparation_progress.json')
                    detail=f"3D 준비: {prep['completed']:,} / {prep['total']:,} 구조"
                else:
                    detail=(f"저장 완료: {progress.get('confirmed_completed_units',0):,} / {progress.get('total_units',16279):,} 구조\n"
                        f"완료 샤드: {progress.get('completed_shards',0)} / 33\n"
                        f"진행 중 작업 출력: {progress.get('current_job_output_names_seen',0)}개 (검증 전)")
                notify('TYK2 도킹 진행률',detail+'\n\n'+str(BASE/'progress.json'),'progress')
                next_notice=time.monotonic()+3600
        except Exception as exc:
            write(BASE/'monitor_warning.json',dict(reason=str(exc),updated_utc=utc()))

def main():
    lock=(BASE/'pipeline.lock').open('a+b');lock.seek(0)
    if not lock.read(1):lock.write(b'0');lock.flush()
    lock.seek(0)
    try:msvcrt.locking(lock.fileno(),msvcrt.LK_NBLCK,1)
    except OSError:
        print('Pipeline already active; no duplicate launched',flush=True);return
    selection=read(BASE/'mode_selection.json')
    if not selection.get('full_execution_allowed'):
        write(BASE/'pipeline_status.json',dict(status='not_started_time_budget',updated_utc=utc()));return
    state=dict(status='running',pid=os.getpid(),mode=selection['selected']['name'],started_utc=utc())
    write(BASE/'pipeline_status.json',state)
    stop=threading.Event();thread=threading.Thread(target=watch,args=(stop,),daemon=True);thread.start()
    failed=None
    try:
        subprocess.run([sys.executable,str(BASE/'run_with_progress.py')],check=True,cwd=PROJECT)
        state.update(status='summarizing',updated_utc=utc());write(BASE/'pipeline_status.json',state)
        subprocess.run([sys.executable,str(BASE/'summarize_docking.py')],check=True,cwd=PROJECT)
        audit=read(BASE/'completion_audit.json');validation=read(BASE/'summary_validation.json')
        assert audit['complete'] and validation['complete'] and audit['input_equals_success_union_failure']
        state.update(status='complete',completed_utc=utc(),successful_IDs=audit['successful_IDs'],failed_IDs=audit['failed_IDs'])
        write(BASE/'pipeline_status.json',state)
        write(BASE/'progress.json',dict(status='complete',completed_units=audit['unique_input_structures'],completed_IDs=audit['input_IDs'],updated_utc=utc()))
        print('PIPELINE_COMPLETE',json.dumps(state),flush=True)
    except BaseException as exc:
        failed=str(exc);state.update(status='stopped',reason=failed,updated_utc=utc());write(BASE/'pipeline_status.json',state)
        write(BASE/'pipeline_error.json',dict(reason=failed,traceback=traceback.format_exc(),updated_utc=utc()))
        print('PIPELINE_STOPPED',failed,flush=True)
    finally:
        stop.set();thread.join();report();lock.close()
    if failed:
        try:notify('TYK2 도킹 중단',failed+'\n완료 체크포인트는 보존했습니다.\n'+str(BASE/'pipeline_error.json'),'stopped',60)
        finally:sys.exit(1)
    # Only stop the dedicated container after outputs and statistics are verified.
    probe=subprocess.run(['docker','container','inspect',CONTAINER],capture_output=True,text=True)
    if probe.returncode==0:
        obj=json.loads(probe.stdout)[0]
        if obj['Config']['Labels'].get('tyk2_docking_owner')=='experiment/docking_full':
            subprocess.run(['docker','stop',CONTAINER],capture_output=True)
    notify('TYK2 도킹 전체 완료',f"원래 ID {audit['input_IDs']:,}개 대조 완료\n성공 {audit['successful_IDs']:,} / 실패 {audit['failed_IDs']:,}\n"
        f"포즈 {audit['all_poses_retained']:,}개 보존\n분포와 순위 상관관계 계산 완료\n\n{BASE/'README.md'}",'complete',60)

if __name__=='__main__':main()
