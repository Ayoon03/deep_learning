"""Durable child exit status so a lost supervisor never duplicates active jobs."""
from pathlib import Path
import datetime
import json
import os
import subprocess
import sys
import time
import traceback
import psutil


def save(path, state):
    tmp=path.with_name(path.name+'.wrapper.tmp')
    tmp.write_text(json.dumps(state,indent=2,ensure_ascii=False),encoding='utf-8')
    os.replace(tmp,path)


def main():
    path=Path(sys.argv[1]);state=json.loads(path.read_text(encoding='utf-8'))
    state.update(status='starting',wrapper_pid=os.getpid(),wrapper_created=psutil.Process().create_time())
    save(path,state);start=time.perf_counter()
    try:
        with Path(state['log']).open('a',encoding='utf-8') as log:
            child=subprocess.Popen(state['command'],cwd=state['cwd'],stdout=log,stderr=subprocess.STDOUT)
            state.update(status='running',child_pid=child.pid,child_created=psutil.Process(child.pid).create_time())
            save(path,state);code=child.wait()
        state.update(status='complete',exit_code=code,seconds=time.perf_counter()-start,
                     completed_utc=datetime.datetime.now(datetime.timezone.utc).isoformat())
        save(path,state)
    except BaseException as exc:
        state.update(status='error',error=str(exc),traceback=traceback.format_exc());save(path,state)
        raise


if __name__=='__main__':main()
