"""Failure-injection checks for observer I/O; never invokes GNINA."""
from pathlib import Path
import datetime,importlib.util,json,sys
from unittest.mock import patch

BASE=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location('container_job_under_test',BASE/'container_job.py')
job=importlib.util.module_from_spec(spec);spec.loader.exec_module(job)
root=BASE/'repairs'/'20261202_io_recovery'/('observer_test_'+datetime.datetime.now(datetime.timezone.utc).strftime('%Y%m%dT%H%M%S%f'))
root.mkdir(parents=True,exist_ok=True)
configuration=dict(directory=str(root),receptor='fake-receptor.pdb',ligand='fake-input.sdf',box='fake-box.txt',
    seed=20261130,cpu=16,input_count=2,cnn='rescore',exhaustiveness=16,timeout_seconds=100)
config_path=root/'test_spec.json';config_path.write_text(json.dumps(configuration),encoding='utf-8')

class FakeProcess:
    pid=123456
    returncode=0
    def __init__(self):self.calls=0
    def poll(self):self.calls+=1;return None if self.calls<=2 else 0

recorded=[]
def fake_popen(command,**kwargs):recorded.append(command);return FakeProcess()

# Linux resource is not installed on Windows; inject the sole queried measurement.
class FakeUsage:ru_maxrss=0
class FakeResource:
    RUSAGE_CHILDREN=0
    def getrusage(self,_):return FakeUsage()

real_write=job.write
def optional_failure_once(path,value,required=True):
    if Path(path).name=='heartbeat.json' and value['heartbeat_write_errors']==0:return False
    return real_write(path,value,required=required)

with patch.object(sys,'argv',['container_job.py',str(config_path)]), \
     patch.object(job.subprocess,'Popen',side_effect=fake_popen), \
     patch.object(job,'count_output',side_effect=[OSError(61,'No data available'),(2,18),(2,18)]), \
     patch.object(job,'write',side_effect=optional_failure_once), \
     patch.object(job.time,'sleep',return_value=None),patch.object(job,'resource',FakeResource()):
    job.main()
receipt=json.loads((root/'run.json').read_text())
assert receipt['exit_code']==0 and receipt['complete_SDF_records']==18
assert receipt['output_read_errors']==1 and receipt['heartbeat_write_errors']==1
command=recorded[0]
assert command[command.index('--cnn_scoring')+1]=='rescore'
assert command[command.index('--exhaustiveness')+1]=='16'
assert command[command.index('--num_modes')+1]=='9'
assert command[command.index('--seed')+1]=='20261130'
with patch.object(job.os,'replace',side_effect=PermissionError('simulated sharing violation')),patch.object(job.time,'sleep',return_value=None):
    assert real_write(root/'optional.json',{},required=False) is False
    try:real_write(root/'required.json',{},required=True)
    except PermissionError:pass
    else:raise AssertionError('Required result write must report persistent failure')
print('PASS: output read error and heartbeat write error preserve the child job and final receipt; persistent required-write errors remain visible; docking settings unchanged')
