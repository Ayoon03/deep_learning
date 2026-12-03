"""Runs inside the already-started Docker container; times exactly one GNINA call."""
from pathlib import Path
import datetime,json,os,resource,subprocess,sys,time

def write(path,obj):
    path=Path(path);tmp=path.with_name(path.name+'.tmp')
    tmp.write_text(json.dumps(obj,indent=2),encoding='utf-8');os.replace(tmp,path)
def utc():return datetime.datetime.now(datetime.timezone.utc).isoformat()

def count_output(path):
    if not path.exists():return 0,0
    text=path.read_text(errors='replace')
    records=text.split('$$$$')[:-1]
    names=[r.strip().splitlines()[0] for r in records if r.strip()]
    return len(set(names)),len(names)

def main():
    spec=json.loads(Path(sys.argv[1]).read_text(encoding='utf-8'));folder=Path(spec['directory']);folder.mkdir(parents=True,exist_ok=True)
    result=folder/'run.json';heartbeat=folder/'heartbeat.json'
    if result.exists() and json.loads(result.read_text()).get('complete'):return
    cmd=['gnina','--receptor',spec['receptor'],'--ligand',spec['ligand'],'--config',spec['box'],
        '--seed',str(spec['seed']),'--num_modes','9','--cpu',str(spec['cpu']),'--exhaustiveness',str(spec['exhaustiveness']),
        '--scoring','vina','--cnn_scoring',spec['cnn'],'--pose_sort_order','Energy' if spec['cnn']=='none' else 'CNNscore',
        '--out',str(folder/'poses.sdf'),'--log',str(folder/'gnina.log')]
    started=utc();t=time.perf_counter();timed_out=False
    with (folder/'console.log').open('w',encoding='utf-8') as log:
        proc=subprocess.Popen(cmd,stdout=log,stderr=subprocess.STDOUT)
        while proc.poll() is None:
            seconds=time.perf_counter()-t
            if seconds>spec.get('timeout_seconds',43200):
                timed_out=True;proc.terminate()
                try:proc.wait(timeout=30)
                except subprocess.TimeoutExpired:proc.kill();proc.wait()
                break
            n,poses=count_output(folder/'poses.sdf')
            write(heartbeat,dict(pid=proc.pid,started_utc=started,updated_utc=utc(),elapsed_seconds=seconds,
                output_ligand_names_seen=n,complete_SDF_records=poses,expected_inputs=spec['input_count']))
            time.sleep(1)
    elapsed=time.perf_counter()-t
    n,poses=count_output(folder/'poses.sdf')
    write(result,dict(complete=True,command=cmd,exit_code=proc.returncode,timed_out=timed_out,
        gnina_seconds=elapsed,started_utc=started,completed_utc=utc(),input_count=spec['input_count'],
        output_ligand_names_seen=n,complete_SDF_records=poses,
        child_max_RSS_KiB=resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss,
        timing_scope='Inside running container, immediately before GNINA process start through process exit; excludes docker startup and docker exec roundtrip. Includes one GNINA initialization amortized over multi-SDF.'))

if __name__=='__main__':main()
