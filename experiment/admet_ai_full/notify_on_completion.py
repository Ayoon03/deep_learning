"""Local Windows completion notification, after the entire ADMET pipeline finishes."""
from pathlib import Path
import ctypes,datetime,json,msvcrt,os,time,traceback

BASE=Path(__file__).resolve().parent
EXPECTED=2501912

def utc():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def read(path):return json.loads(path.read_text(encoding='utf-8-sig'))
def write(obj):
    path=BASE/'notification_status.json';temp=path.with_suffix('.tmp.json')
    temp.write_text(json.dumps(obj,ensure_ascii=False,indent=2),encoding='utf-8')
    os.replace(temp,path)

def notify(title,message,kind):
    state=dict(status='notification_requested',kind=kind,pid=os.getpid(),requested_utc=utc(),title=title,message=message)
    write(state)
    user32=ctypes.WinDLL('user32',use_last_error=True)
    box=user32.MessageBoxW
    box.argtypes=[ctypes.c_void_p,ctypes.c_wchar_p,ctypes.c_wchar_p,ctypes.c_uint]
    box.restype=ctypes.c_int
    result=box(None,message,title,0x40 if kind=='complete' else 0x30)
    state.update(status='acknowledged' if result else 'notification_error',acknowledged_utc=utc(),dialog_result=result)
    if not result:state['windows_error']=ctypes.get_last_error()
    write(state)

def main():
    lock=(BASE/'notification.lock').open('a+b');lock.seek(0)
    if not lock.read(1):lock.write(b'0');lock.flush()
    lock.seek(0)
    try:msvcrt.locking(lock.fileno(),msvcrt.LK_NBLCK,1)
    except OSError:return
    started=utc()
    while True:
        try:
            pipeline=read(BASE/'pipeline_status.json')
            progress=read(BASE/'progress.json')
            if pipeline.get('status')=='complete':
                audit=read(BASE/'completion_audit.json')
                comparison=read(BASE/'funnel_comparison.json')
                assert audit.get('complete') and audit['input_rows']==audit['output_rows']==EXPECTED
                assert audit['source_unchanged'] and audit['all_batch_ID_hashes_match_input']
                assert len(comparison['results'])==3
                import pyarrow.parquet as pq
                assert pq.ParquetFile(BASE/'admet_ai_ro5_all.parquet').metadata.num_rows==EXPECTED
                labels={'loose':'느슨','normal':'보통','strict':'엄격'}
                counts=[]
                for row in comparison['results']:
                    assert row['final_overlap']==row['final_organic_candidates']
                    counts.append(f"{labels[row['level']]}: {row['final_organic_candidates']:,}개")
                message=(f'ADMET-AI 전체 작업이 완료됐습니다.\n\n'
                    f'전체 행 수: {EXPECTED:,}개 — 검증 완료\n'
                    f"실패 표시 행: {audit['failed_rows']:,}개 — 삭제하지 않고 사유 보존\n"
                    'Parquet 병합, 깔때기 비교 및 교집합 검사까지 완료했습니다.\n\n'
                    '최종 후보 수\n'+'\n'.join(counts)+'\n\n결과 보고서:\n'+str(BASE/'README.md'))
                notify('ADMET-AI 전체 처리 완료',message,'complete');break
            if pipeline.get('status')=='stopped':
                reason='상세 원인은 last_stop.json 및 logs 폴더를 확인해 주세요.'
                path=BASE/'last_stop.json'
                if path.exists():reason=str(read(path).get('reason',reason))[:900]
                notify('ADMET-AI 작업 중단 알림',f"작업이 완료 전에 중단됐습니다.\n완료된 배치: {progress.get('rows_committed',0):,}행\n\n{reason}\n\n체크포인트가 보존되어 있습니다.\n{BASE}",'stopped');break
            write(dict(status='watching',pid=os.getpid(),started_utc=started,checked_utc=utc(),pipeline_stage=pipeline.get('status'),
                completed_batch_rows=progress.get('rows_committed',0),current_batch_rows=progress.get('rows_in_current_batch',0),
                expected_rows=EXPECTED,notification_channel='Local Windows information dialog',check_interval_seconds=30))
        except (FileNotFoundError,json.JSONDecodeError):
            pass
        except Exception:
            write(dict(status='verification_error',pid=os.getpid(),checked_utc=utc(),traceback=traceback.format_exc()))
        time.sleep(30)
    lock.close()

if __name__=='__main__':main()
