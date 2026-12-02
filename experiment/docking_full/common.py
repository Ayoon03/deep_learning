"""Fixed inputs and reproducibility helpers for the authorized docking run."""
from pathlib import Path
import datetime,hashlib,json,os
BASE=Path(__file__).resolve().parent
EXP=BASE.parent
PROJECT=EXP.parent
PRIMARY=EXP/'activity_model/candidate_analysis/organic_candidates_with_regression.parquet'
LIBRARY=EXP/'activity_model/full_ro5_screen/ro5_activity_scores.parquet'
RECEPTOR=EXP/'receptor/8S9A_A_receptor.pdb'
BOX=EXP/'receptor/docking_box.json'
IMAGE='gnina/gnina:v1.3.3'
IMAGE_ID='sha256:9da3dc61eef272cecb60798933a9a977d028c47024845fdf1f05a941ce5e25a2'
SEED=20261130
CPU=16
SHARD_SIZE=500
CONTAINER='tyk2-docking-full-20261201'
MODES=[dict(name='none_e8',cnn='none',exhaustiveness=8),dict(name='rescore_e8',cnn='rescore',exhaustiveness=8),dict(name='rescore_e16',cnn='rescore',exhaustiveness=16)]

def utc():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def read(path):return json.loads(Path(path).read_text(encoding='utf-8-sig'))
def write(path,obj):
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True);temp=path.with_name(path.name+'.tmp')
    temp.write_text(json.dumps(obj,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8');os.replace(temp,path)
def sha(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as f:
        for chunk in iter(lambda:f.read(4*1024*1024),b''):h.update(chunk)
    return h.hexdigest()
def container_path(path):return '/work/'+Path(path).resolve().relative_to(EXP.resolve()).as_posix()
def sdf_records(path):
    """Read only complete SDF records; trailing interrupted data is not a pose."""
    if not Path(path).exists():return
    buf=[]
    with Path(path).open(encoding='utf-8',errors='replace') as f:
        for line in f:
            buf.append(line)
            if line.strip()=='$$$$':yield ''.join(buf);buf=[]

