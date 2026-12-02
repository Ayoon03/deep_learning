"""Persistent CUDA inference process; feature chemistry stays in original RDKit environment."""
import sys,json
from pathlib import Path
import numpy as np
import torch
from enhancement_gpu import network

def main():
    assert torch.cuda.is_available(), 'CUDA required'
    folder=Path(sys.argv[1]); models={};torch.set_num_threads(4)
    for name in ['jh2_mixed_classifier','jh2_wt_classifier']:
        c=torch.load(folder/f'{name}_MLP.pt',map_location='cuda',weights_only=True)
        net=network(c['input_dim']).cuda();net.load_state_dict(c['state_dict']);net.eval()
        sc=json.loads((folder/f'{name}_scaler.json').read_text())
        models[name]=(net,np.asarray(sc['mean'],dtype=np.float64),np.asarray(sc['scale'],dtype=np.float64))
    print(json.dumps(dict(ready=True,GPU=torch.cuda.get_device_name(0),torch_version=torch.__version__)),flush=True)
    for line in sys.stdin:
        request=json.loads(line)
        if request.get('stop'):break
        raw=np.load(request['features']);result={}
        with torch.no_grad():
            for name,(net,mean,scale) in models.items():
                # Match StandardScaler float32 in-place rounding used during fitting.
                props=raw[:,2048:].copy();props-=mean;props/=scale
                transformed=np.concatenate([props,raw[:,:2048]],axis=1).astype(np.float32)
                x=torch.tensor(transformed,device='cuda')
                result[name]=torch.sigmoid(net(x).squeeze(1)).cpu().numpy()
        np.savez(request['output'],**result)
        print(json.dumps(dict(ok=True,rows=len(raw))),flush=True)

if __name__=='__main__':main()
