"""CUDA inference from bounded shared-memory fingerprint/property batches."""
import sys,json,time
from pathlib import Path
from multiprocessing import shared_memory
import numpy as np
import torch
from enhancement_gpu import network

def main():
    assert torch.cuda.is_available(),'CUDA required'
    folder=Path(sys.argv[1]); models={};torch.set_num_threads(4)
    for name in ['jh2_mixed_classifier','jh2_wt_classifier']:
        c=torch.load(folder/f'{name}_MLP.pt',map_location='cuda',weights_only=True)
        model=network(c['input_dim']).cuda();model.load_state_dict(c['state_dict']);model.eval()
        s=json.loads((folder/f'{name}_scaler.json').read_text())
        models[name]=(model,np.asarray(s['mean']),np.asarray(s['scale']))
    print(json.dumps(dict(ready=True,GPU=torch.cuda.get_device_name(0),torch=torch.__version__,cuda=torch.version.cuda)),flush=True)
    for line in sys.stdin:
        request=json.loads(line)
        if request.get('stop'):break
        start=time.perf_counter();n=request['rows'];capacity=request['capacity']
        fs=shared_memory.SharedMemory(name=request['fingerprints']);ds=shared_memory.SharedMemory(name=request['descriptors'])
        try:
            fp=np.ndarray((capacity,2048),np.uint8,buffer=fs.buf)
            props=np.ndarray((capacity,16),np.float32,buffer=ds.buf)
            valid=np.flatnonzero(np.isfinite(props[:n]).all(axis=1));out=np.full((n,2),np.nan,np.float32)
            torch.cuda.reset_peak_memory_stats()
            with torch.inference_mode():
                for j,(name,(model,mean,scale)) in enumerate(models.items()):
                    for startrow in range(0,len(valid),4096):
                        idx=valid[startrow:startrow+4096]
                        scaled=props[idx].copy();scaled-=mean;scaled/=scale
                        x=np.concatenate([scaled,fp[idx]],axis=1).astype(np.float32,copy=False)
                        pred=torch.sigmoid(model(torch.from_numpy(x).to('cuda')).squeeze(1))
                        out[idx,j]=pred.cpu().numpy()
            np.save(request['output'],out)
            result=dict(ok=True,rows=n,valid=len(valid),seconds=time.perf_counter()-start,
                        peak_cuda_allocated_bytes=torch.cuda.max_memory_allocated())
            del fp,props
        finally:fs.close();ds.close()
        print(json.dumps(result),flush=True)

if __name__=='__main__':main()
