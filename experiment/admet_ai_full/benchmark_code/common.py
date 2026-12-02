"""Shared bounded I/O and provenance helpers; no model inference on import."""
from pathlib import Path
import datetime,hashlib,json,os

BASE=Path(__file__).resolve().parent
PROJECT=BASE.parent.parent
OLD=BASE.parent/'admet_ai'
SOURCE=BASE.parent/'activity_model/full_ro5_screen/ro5_activity_scores.parquet'
EXPECTED_ROWS=2501912
BATCH_SIZE=50000
MICRO_SIZE=1024
CPU_LIMIT=os.cpu_count() or 1
SELECTED_REFERENCE=BASE/'reference/drugbank_2579_admet_2_0_1.csv'
GIB=1024**3

def utc():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def sha(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as f:
        for block in iter(lambda:f.read(8*1024*1024),b''):h.update(block)
    return h.hexdigest()
def read(path):return json.loads(Path(path).read_text(encoding='utf-8'))
def write(path,obj):
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True)
    tmp=path.with_name(path.name+'.tmp')
    tmp.write_text(json.dumps(obj,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')
    os.replace(tmp,path)
def ordered_id_hash(frame):
    h=hashlib.sha256()
    for row in frame[['source_row_number','chembl_id']].itertuples(index=False,name=None):
        h.update(f'{row[0]}\t{row[1]}\n'.encode())
    return h.hexdigest()
def percentile_rank(sorted_reference,values):
    import numpy as np
    values=np.asarray(values,dtype=float)
    left=np.searchsorted(sorted_reference,values,side='left')
    right=np.searchsorted(sorted_reference,values,side='right')
    result=(left+right+(left<right))*(50.0/len(sorted_reference))
    result[np.isnan(values)]=np.nan
    return result

def apply_cpu_and_ram_limits():
    """Cap this single process's resident working set; no child data loaders."""
    import ctypes,psutil
    proc=psutil.Process()
    allowed=proc.cpu_affinity()
    selected=allowed[:min(CPU_LIMIT,len(allowed))]
    if not selected:raise RuntimeError('No CPUs available')
    proc.cpu_affinity(selected)
    if os.name!='nt':raise RuntimeError('This launcher requires the audited Windows working-set limit')
    kernel=ctypes.WinDLL('kernel32',use_last_error=True)
    kernel.GetCurrentProcess.restype=ctypes.c_void_p
    fn=kernel.SetProcessWorkingSetSizeEx
    fn.argtypes=[ctypes.c_void_p,ctypes.c_size_t,ctypes.c_size_t,ctypes.c_uint32]
    fn.restype=ctypes.c_int
    cap=int(3.5*GIB)
    if not fn(kernel.GetCurrentProcess(),1024*1024,cap,4):raise ctypes.WinError(ctypes.get_last_error())
    return dict(logical_cpu_affinity=selected,logical_cpu_limit=len(selected),host_logical_cpus=psutil.cpu_count(),
        hard_working_set_max_bytes=cap,host_batch_budget_bytes=4*GIB,child_data_loader_processes=0)
