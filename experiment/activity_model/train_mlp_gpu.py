"""CUDA-only MLP worker: input arrays/preprocessing are fitted on train only."""
from pathlib import Path
import json, random, time
import numpy as np
import torch
from torch import nn

ROOT=Path(__file__).resolve().parent
SEED=20261130

def main():
    assert torch.cuda.is_available(), 'GPU requested: CUDA is required; no CPU fallback'
    random.seed(SEED); np.random.seed(SEED); torch.manual_seed(SEED); torch.cuda.manual_seed_all(SEED)
    torch.backends.cudnn.benchmark=False
    torch.backends.cudnn.deterministic=True
    torch.set_num_threads(4)
    device=torch.device('cuda:0')
    data=np.load(ROOT/'jh2_features.npz')
    X=torch.as_tensor(data['X_scaled'],device=device)
    Xb=torch.as_tensor(data['Xb_scaled'],device=device)
    y=torch.as_tensor(data['y'],device=device)
    ti=torch.as_tensor(data['train_idx'],device=device)
    vi=torch.as_tensor(data['validation_idx'],device=device)
    ymean=y[ti].mean(); ystd=y[ti].std(unbiased=False).clamp(min=1e-6)
    model=nn.Sequential(nn.Linear(X.shape[1],256),nn.ReLU(),nn.Dropout(.2),
                        nn.Linear(256,64),nn.ReLU(),nn.Dropout(.2),nn.Linear(64,1)).to(device)
    optimizer=torch.optim.AdamW(model.parameters(),lr=.001,weight_decay=.001)
    history=[]; best=float('inf'); patience=40; stale=0; start=time.time()
    for epoch in range(1,401):
        model.train(); order=ti[torch.randperm(len(ti),device=device)]
        losses=[]
        for batch in order.split(64):
            optimizer.zero_grad(set_to_none=True)
            pred=model(X[batch]).squeeze(1)
            loss=nn.functional.mse_loss(pred,(y[batch]-ymean)/ystd)
            loss.backward(); torch.nn.utils.clip_grad_norm_(model.parameters(),5.0)
            optimizer.step(); losses.append(loss.item())
        model.eval()
        with torch.no_grad(): val=float((model(X[vi]).squeeze(1)*ystd+ymean-y[vi]).abs().mean())
        history.append(dict(epoch=epoch,train_standardized_MSE=float(np.mean(losses)),validation_MAE=val))
        if val<best-1e-5:
            best=val; best_epoch=epoch; stale=0
            checkpoint={k:v.detach().cpu().clone() for k,v in model.state_dict().items()}
        else: stale+=1
        if epoch%25==0: print('MLP',epoch,'validation_MAE',round(val,4),flush=True)
        if stale>=patience: break
    model.load_state_dict(checkpoint); model.eval()
    with torch.no_grad():
        pred=(model(X).squeeze(1)*ystd+ymean).cpu().numpy()
        bench=(model(Xb).squeeze(1)*ystd+ymean).cpu().numpy()
    np.savez(ROOT/'jh2_mlp_predictions.npz',predictions=pred,benchmark_predictions=bench)
    torch.save(dict(state_dict=checkpoint,input_dim=X.shape[1],hidden_dims=[256,64],
                    dropout=.2,y_mean=float(ymean),y_std=float(ystd),seed=SEED,
                    descriptor_scaler_file='jh2_preprocessor.joblib'),ROOT/'jh2_mlp.pt')
    audit=dict(torch_version=torch.__version__,cuda_version=torch.version.cuda,
               device=str(device),GPU=torch.cuda.get_device_name(0),seed=SEED,
               actual_parameter_device=str(next(model.parameters()).device),
               epochs_run=len(history),best_epoch=best_epoch,best_validation_MAE=best,
               batch_size=64,learning_rate=.001,weight_decay=.001,patience=patience,
               seconds=time.time()-start,history=history)
    (ROOT/'mlp_training_audit.json').write_text(json.dumps(audit,indent=2),encoding='utf-8')
    print('MLP_DONE',audit['GPU'],'best_epoch',best_epoch,'best_validation_MAE',best,flush=True)

if __name__=='__main__': main()
