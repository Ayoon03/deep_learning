"""Container lifecycle, multi-SDF jobs, and all-pose score extraction."""
from common import *
import collections,math,re,subprocess,time
from functools import lru_cache

@lru_cache(maxsize=20000)
def input_elements(ident):
    from rdkit import Chem
    block=next(sdf_records(BASE/'inputs'/f'{ident}.sdf'))
    mol=Chem.MolFromMolBlock(block,sanitize=False,removeHs=False)
    if mol is None:raise ValueError('Invalid prepared input SDF')
    return sorted(a.GetAtomicNum() for a in mol.GetAtoms() if a.GetAtomicNum()>1)

def validate_pose(block,ident):
    from rdkit import Chem,rdBase
    import numpy as np
    # GNINA/OpenBabel may retain a 2D header although its coordinates are 3D.
    # Keep the raw SDF unchanged; the finite coordinate/composition checks are explicit.
    with rdBase.BlockLogs():mol=Chem.MolFromMolBlock(block,sanitize=False,removeHs=False)
    if mol is None or mol.GetNumConformers()!=1:raise ValueError('Unreadable output geometry')
    if not np.isfinite(mol.GetConformer().GetPositions()).all():raise ValueError('Non-finite output coordinates')
    elements=sorted(a.GetAtomicNum() for a in mol.GetAtoms() if a.GetAtomicNum()>1)
    if elements!=input_elements(ident):raise ValueError('Output heavy-element composition differs from input')

def ensure_container():
    image=json.loads(subprocess.check_output(['docker','image','inspect',IMAGE],text=True))[0]
    assert image['Id']==IMAGE_ID
    probe=subprocess.run(['docker','container','inspect',CONTAINER],capture_output=True,text=True)
    if probe.returncode==0:
        obj=json.loads(probe.stdout)[0]
        assert obj['Config']['Labels'].get('tyk2_docking_owner')=='experiment/docking_full'
        assert obj['Image']==IMAGE_ID,'Dedicated container uses a different GNINA image'
        if not obj['State']['Running']:subprocess.run(['docker','start',CONTAINER],check=True,capture_output=True)
        return
    t=time.perf_counter()
    cmd=['docker','run','-d','--name',CONTAINER,'--gpus','all','--cpus',str(CPU),'--memory','12g',
        '--label','tyk2_docking_owner=experiment/docking_full','--mount',f'type=bind,source={EXP},target=/work',
        IMAGE,'sleep','infinity']
    value=subprocess.check_output(cmd,text=True).strip()
    subprocess.run(['docker','exec',CONTAINER,'true'],check=True)
    write(BASE/'container_start.json',dict(container=CONTAINER,id=value,image_id=IMAGE_ID,
        docker_creation_and_readiness_seconds=time.perf_counter()-t,started_utc=utc(),command=cmd))

def run_job(folder,input_path,mode,count,timeout=43200):
    folder=Path(folder);folder.mkdir(parents=True,exist_ok=True)
    spec=dict(directory=container_path(folder),receptor=container_path(RECEPTOR),ligand=container_path(input_path),
        box=container_path(BASE/'inputs/gnina_box.txt'),seed=SEED,cpu=CPU,input_count=count,
        cnn=mode['cnn'],exhaustiveness=mode['exhaustiveness'],timeout_seconds=timeout)
    spec['input_sha256']=sha(input_path)
    if (folder/'job.json').exists():
        previous=read(folder/'job.json')
        if 'input_sha256' in previous:assert previous==spec,'A resumed job must have identical inputs/settings'
    write(folder/'job.json',spec)
    if not (folder/'run.json').exists() and (folder/'heartbeat.json').exists():
        hb=read(folder/'heartbeat.json')
        probe=subprocess.run(['docker','exec',CONTAINER,'cat',f"/proc/{hb['pid']}/cmdline"],capture_output=True)
        alive=probe.returncode==0 and b'gnina' in probe.stdout and spec['ligand'].encode() in probe.stdout
        if alive:
            while not (folder/'run.json').exists():
                time.sleep(5)
                check=subprocess.run(['docker','exec',CONTAINER,'test','-d',f"/proc/{hb['pid']}"],capture_output=True)
                if check.returncode and not (folder/'run.json').exists():break
        if not (folder/'run.json').exists():
            write(folder/'run.json',dict(complete=True,exit_code=-999,timed_out=False,interrupted=True,
                gnina_seconds=hb.get('elapsed_seconds',0),input_count=count,completed_utc=utc(),
                reason='Recovered interrupted container job; preserve complete output groups and retry only unresolved inputs'))
    if not (folder/'run.json').exists():
        t=time.perf_counter()
        cmd=['docker','exec',CONTAINER,'python3','/work/docking_full/container_job.py',container_path(folder/'job.json')]
        with (folder/'docker_exec.log').open('w',encoding='utf-8') as handle:
            result=subprocess.run(cmd,stdout=handle,stderr=subprocess.STDOUT)
        if result.returncode or not (folder/'run.json').exists():raise RuntimeError(f'Docker execution interrupted: {folder}; see docker_exec.log')
        internal=read(folder/'run.json')
        write(folder/'host_timing.json',dict(docker_exec_wall_seconds=time.perf_counter()-t,
            gnina_seconds=internal['gnina_seconds'],command=cmd,completed_utc=utc()))
    return read(folder/'run.json')

def parse_output(path,expected,cnn,require_complete=True,exit_code=0):
    expected=set(expected);groups=collections.OrderedDict();bad=[]
    for index,block in enumerate(sdf_records(path)):
        ident=block.lstrip('\r\n').splitlines()[0].strip()
        if ident not in expected:raise ValueError(f'Unrecognized output ID {ident!r} in {path}')
        props={m.group(1).strip():m.group(2).strip() for m in re.finditer(r'>\s*<([^>]+)>[^\n]*\n([^\n]*)',block)}
        try:
            validate_pose(block,ident)
            affinity=float(props['minimizedAffinity']);score=float(props['CNNscore']) if cnn!='none' else None
            cnnaffinity=float(props['CNNaffinity']) if cnn!='none' else None
            if not math.isfinite(affinity) or (cnn!='none' and not all(math.isfinite(v) for v in [score,cnnaffinity])):
                raise ValueError('Non-finite docking score')
            group=groups.setdefault(ident,[])
            group.append(dict(dock_id=ident,rank=len(group)+1,affinity=affinity,CNNscore=score,CNNaffinity=cnnaffinity,
                sdf_record_index=index,pose_file=str(Path(path).relative_to(BASE)),block=block))
        except Exception as exc:bad.append(dict(dock_id=ident,error=f'{type(exc).__name__}: {exc}'))
    # On interruption, a final incomplete group cannot be certified unless all 9 records exist.
    if exit_code!=0 and groups:
        last=next(reversed(groups))
        if len(groups[last])<9:del groups[last]
    for ident,rows in list(groups.items()):
        if len(rows)>9:
            bad.append(dict(dock_id=ident,error='More than 9 output poses; duplicate title or corrupt result'));del groups[ident]
    for row in bad:groups.pop(row['dock_id'],None)
    return groups,bad
