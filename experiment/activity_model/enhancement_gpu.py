"""CUDA-only regression/classification training and checkpoint inference worker."""
import argparse,json,time,random
from pathlib import Path
import numpy as np
import torch
from torch import nn

def auc(y,p):
    _,inv,counts=np.unique(p,return_inverse=True,return_counts=True)
    ranks=(np.cumsum(counts)-(counts-1)/2)[inv]
    n=int(y.sum()); return float((ranks[y==1].sum()-n*(n+1)/2)/(n*(len(y)-n)))
def network(n):
    return nn.Sequential(nn.Linear(n,256),nn.ReLU(),nn.Dropout(.2),nn.Linear(256,64),nn.ReLU(),nn.Dropout(.2),nn.Linear(64,1))
def predict(net,x,c):
    net.eval(); out=[]
    with torch.no_grad():
        for batch in x.split(2048):
            z=net(batch).squeeze(1)
            out.append((torch.sigmoid(z) if c.get('task')=='classification' else z*c['y_std']+c['y_mean']).cpu().numpy())
    return np.concatenate(out)
def run(job):
    seed=20261130; random.seed(seed); np.random.seed(seed); torch.manual_seed(seed); torch.cuda.manual_seed_all(seed)
    assert torch.cuda.is_available(), 'CUDA required; no CPU fallback'
    torch.set_num_threads(4); torch.backends.cudnn.benchmark=False; torch.backends.cudnn.deterministic=True
    x=torch.tensor(np.load(job['features']),device='cuda',dtype=torch.float32)
    if job['mode']=='predict':
        c=torch.load(job['checkpoint'],map_location='cuda',weights_only=True)
        net=network(c['input_dim']).cuda(); net.load_state_dict(c['state_dict'])
        np.save(job['output'],predict(net,x,c)); return
    d=np.load(job['data']); y=torch.tensor(d['y'],device='cuda',dtype=torch.float32)
    ti=torch.tensor(d['train_idx'],device='cuda'); vi=torch.tensor(d['validation_idx'],device='cuda')
    task=job['task']; mean=float(y[ti].mean()) if task=='regression' else 0.
    std=float(y[ti].std(unbiased=False).clamp(min=1e-6)) if task=='regression' else 1.
    pos_weight=float((y[ti]==0).sum()/(y[ti]==1).sum()) if task=='classification' else None
    lossfn=nn.BCEWithLogitsLoss(pos_weight=torch.tensor(pos_weight,device='cuda')) if task=='classification' else nn.MSELoss()
    net=network(x.shape[1]).cuda(); optim=torch.optim.AdamW(net.parameters(),lr=.001,weight_decay=.001)
    if job['mode']=='refit':
        start=time.time()
        for epoch in range(int(job['epochs'])):
            net.train(); order=ti[torch.randperm(len(ti),device='cuda')]
            for ix in order.split(128):
                optim.zero_grad(set_to_none=True)
                loss=lossfn(net(x[ix]).squeeze(1),(y[ix]-mean)/std);loss.backward()
                torch.nn.utils.clip_grad_norm_(net.parameters(),5);optim.step()
        c=dict(state_dict={k:v.detach().cpu().clone() for k,v in net.state_dict().items()},input_dim=x.shape[1],
               hidden_dims=[256,64],dropout=.2,task=task,y_mean=mean,y_std=std,seed=seed)
        torch.save(c,job['checkpoint']);np.save(job['output'],predict(net,x,c))
        Path(job['audit']).write_text(json.dumps(dict(task=task,GPU=torch.cuda.get_device_name(0),torch_version=torch.__version__,
           cuda_version=torch.version.cuda,epochs=job['epochs'],training_rows=len(ti),pos_weight=pos_weight,
           selection='Epoch count fixed from previous validation split; all development rows refitted; no new test performance claimed',
           seconds=time.time()-start),indent=2),encoding='utf-8')
        print('REFIT_DONE',job['name'],len(ti),flush=True);return
    best=float('inf'); stale=0; history=[]; start=time.time()
    for epoch in range(1,401):
        net.train(); order=ti[torch.randperm(len(ti),device='cuda')]; losses=[]
        for ix in order.split(128 if task=='classification' else 64):
            optim.zero_grad(set_to_none=True); p=net(x[ix]).squeeze(1)
            loss=lossfn(p,(y[ix]-mean)/std); loss.backward()
            torch.nn.utils.clip_grad_norm_(net.parameters(),5); optim.step(); losses.append(float(loss.detach()))
        c=dict(task=task,y_mean=mean,y_std=std)
        pv=predict(net,x[vi],c); yv=y[vi].cpu().numpy()
        value=auc(yv,pv) if task=='classification' else float(np.mean(abs(yv-pv)))
        criterion=-value if task=='classification' else value
        history.append(dict(epoch=epoch,train_loss=float(np.mean(losses)),validation_score=value))
        if criterion<best-1e-6:
            best=criterion; bestepoch=epoch; stale=0; state={k:v.detach().cpu().clone() for k,v in net.state_dict().items()}
        else: stale+=1
        if epoch%50==0: print(job['name'],'EPOCH',epoch,'VALIDATION',round(value,5),flush=True)
        if stale>=40: break
    net.load_state_dict(state)
    c=dict(state_dict=state,input_dim=x.shape[1],hidden_dims=[256,64],dropout=.2,task=task,y_mean=mean,y_std=std,seed=seed)
    torch.save(c,job['checkpoint']); np.save(job['output'],predict(net,x,c))
    Path(job['audit']).write_text(json.dumps(dict(task=task,GPU=torch.cuda.get_device_name(0),torch_version=torch.__version__,
        cuda_version=torch.version.cuda,actual_parameter_device=str(next(net.parameters()).device),seed=seed,
        best_epoch=bestepoch,best_validation_score=-best if task=='classification' else best,
        selection_metric='ROC_AUC' if task=='classification' else 'MAE',pos_weight=pos_weight,
        seconds=time.time()-start,history=history),indent=2),encoding='utf-8')
    print('GPU_DONE',job['name'],'epoch',bestepoch,flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('jobs'); args=p.parse_args()
    for job in json.loads(Path(args.jobs).read_text(encoding='utf-8')): run(job)
