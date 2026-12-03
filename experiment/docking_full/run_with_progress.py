"""Run unchanged docking worker with a resilient progress-only monitor adapter.

Core docking source/signatures, inputs, scores and checkpoint semantics remain
unchanged. This adapter replaces only the observer callback at runtime; its hash
is recorded in resume_audit.json with the supervisor and monitoring helper.
"""
from common import *
import traceback
import run_full
from monitor_recovery import snapshot,save_retry

def monitor(stop):
    while not stop.wait(10):
        try:
            value=snapshot()
            if value is not None:
                save_retry(BASE/'progress.json',value)
                save_retry(BASE/'monitor_recovery_status.json',dict(status='watching',pid=os.getpid(),
                    updated_utc=utc(),mode='integrated_observer_with_retry',
                    note='Includes retained complete groups from resumed shard; no separate progress writer'))
        except Exception as exc:
            try:save_retry(BASE/'monitor_warning.json',dict(reason=str(exc),updated_utc=utc(),retrying=True))
            except Exception:pass

if __name__=='__main__':
    run_full.monitor=monitor
    try:run_full.main()
    except BaseException as exc:
        save_retry(BASE/'last_stop.json',dict(exception=type(exc).__name__,reason=str(exc),
            traceback=traceback.format_exc(),updated_utc=utc()))
        save_retry(BASE/'progress.json',dict(status='stopped',reason=str(exc),updated_utc=utc()))
        raise
