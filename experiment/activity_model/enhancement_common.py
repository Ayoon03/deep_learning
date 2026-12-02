from pathlib import Path
import json, math, hashlib
import numpy as np
from sklearn.metrics import roc_auc_score,average_precision_score,mean_absolute_error,r2_score
from scipy.stats import spearmanr

BASE=Path(__file__).resolve().parent
OUT=BASE/'enhancement'; OUT.mkdir(exist_ok=True)
SEED=20261130
GPU_PYTHON='C:/Users/DS/miniconda3/envs/reinvent4/python.exe'
def write(path,value):
    Path(path).write_text(json.dumps(value,indent=2,ensure_ascii=False,allow_nan=False),encoding='utf-8')
def sha(path):
    h=hashlib.sha256()
    with open(path,'rb') as f:
        for block in iter(lambda:f.read(1024*1024),b''): h.update(block)
    return h.hexdigest()
def classification_metrics(y,score):
    y=np.asarray(y,dtype=int); score=np.asarray(score,dtype=float)
    assert set(y)=={0,1} and np.isfinite(score).all()
    out=dict(n=len(y),positives=int(y.sum()),assumed_negatives=int((y==0).sum()),
             ROC_AUC=float(roc_auc_score(y,score)),average_precision=float(average_precision_score(y,score)))
    # Include ceil(f*N) molecules. At a tied cutoff, use the expected number of
    # positives under uniform random tie-breaking, not input row order.
    for fraction in [.01,.05]:
        k=math.ceil(fraction*len(y)); threshold=np.sort(score)[-k]
        above=score>threshold; tied=score==threshold; remaining=k-int(above.sum())
        hits=float(y[above].sum()+remaining*y[tied].mean())
        out[f'EF_{int(fraction*100)}pct']=dict(value=hits/k/(y.sum()/len(y)),
            selected_n=k,expected_positive_hits=hits,recall=hits/y.sum(),cutoff_score=float(threshold),
            tied_at_cutoff=int(tied.sum()),tie_policy='uniform expected hits')
    return out
def regression_metrics(y,pred):
    y=np.asarray(y,dtype=float); pred=np.asarray(pred,dtype=float)
    rho=float(spearmanr(y,pred).statistic) if np.ptp(pred)>0 and np.ptp(y)>0 else None
    return dict(n=len(y),MAE=float(mean_absolute_error(y,pred)),R2=float(r2_score(y,pred)),Spearman=rho)
def assign_split(frame,locked=None):
    """Keep scaffold intact, preserving existing positive folds when provided."""
    locked=locked or {}; result=np.full(len(frame),'',dtype=object)
    for sc,idx in frame.groupby('scaffold').groups.items():
        if sc in locked: result[list(idx)]=locked[sc]
    # Balance remaining background/class groups against the requested row counts.
    targets={'train':int(.7*len(frame)),'validation':int(.15*len(frame))}
    groups={s:list(i) for s,i in frame.groupby('scaffold').groups.items() if not result[list(i)[0]]}
    for sc in sorted(groups,key=lambda s:(-len(groups[s]),hashlib.sha256((str(SEED)+s).encode()).hexdigest())):
        ix=groups[sc]
        if int((result=='train').sum())+len(ix)<=targets['train']: name='train'
        elif int((result=='validation').sum())+len(ix)<=targets['validation']: name='validation'
        else: name='test'
        result[ix]=name
    assert all(result!='')
    return result
