"""Persistent full-run supervisor: infer, merge, compare funnels, then report."""
import subprocess,sys,time
from common import *

def main():
    import ctypes
    ctypes.windll.kernel32.SetThreadExecutionState(0x80000001)
    write(BASE/'pipeline_status.json',dict(status='starting',started_utc=utc(),pid=os.getpid()))
    steps=[('prediction',['run_full.py','--resume-full']),('funnel_comparison',['analyze_funnels.py']),('report',['write_report.py'])]
    for label,args in steps:
        write(BASE/'pipeline_status.json',dict(status=label,updated_utc=utc(),pid=os.getpid()))
        print('PIPELINE',label,flush=True)
        child=subprocess.Popen([sys.executable,str(BASE/args[0]),*args[1:]],cwd=PROJECT)
        last_rows=-1
        while child.poll() is None:
            write(BASE/'supervisor_heartbeat.json',dict(stage=label,child_pid=child.pid,supervisor_pid=os.getpid(),updated_utc=utc()))
            if label=='prediction' and (BASE/'progress.json').exists():
                progress=read(BASE/'progress.json')
                if progress.get('rows_committed',0)!=last_rows:
                    last_rows=progress.get('rows_committed',0)
                    subprocess.run([sys.executable,str(BASE/'write_report.py')],cwd=PROJECT)
            time.sleep(15)
        if child.returncode:
            write(BASE/'pipeline_status.json',dict(status='stopped',stage=label,exit_code=child.returncode,updated_utc=utc()))
            progress=read(BASE/'progress.json') if (BASE/'progress.json').exists() else {}
            progress.update(status='stopped',stopped_stage=label,exit_code=child.returncode,updated_utc=utc())
            write(BASE/'progress.json',progress)
            subprocess.run([sys.executable,str(BASE/'write_report.py')],cwd=PROJECT)
            raise SystemExit(child.returncode)
    write(BASE/'pipeline_status.json',dict(status='complete',completed_utc=utc()))
    print('PIPELINE_COMPLETE',flush=True)

if __name__=='__main__':
    try:main()
    finally:
        import ctypes
        ctypes.windll.kernel32.SetThreadExecutionState(0x80000000)
