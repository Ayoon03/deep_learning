"""New models; original JH2 checkpoints and their validation records stay intact."""
import json,subprocess,os
os.environ.setdefault('OMP_NUM_THREADS','6')
import numpy as np
import pandas as pd
import joblib
from sklearn.ensemble import GradientBoostingRegressor,HistGradientBoostingClassifier
from sklearn.compose import ColumnTransformer
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import Pipeline
from sklearn.metrics import roc_auc_score,mean_absolute_error
from threadpoolctl import threadpool_limits
from enhancement_common import BASE,OUT,SEED,GPU_PYTHON,write,classification_metrics,regression_metrics

def preprocessing():
    return ColumnTransformer([('descriptors',StandardScaler(),list(range(2048,2064)))],remainder='passthrough')

def main():
    jobs=[]; report={}
    for name in ['jh1_regression','jh2_wt_regression','jh2_mixed_classifier','jh2_wt_classifier']:
        d=pd.read_csv(OUT/f'{name}.csv',keep_default_na=False); X=np.load(OUT/f'{name}_features.npy')
        task='classification' if name.endswith('classifier') else 'regression'
        y=d.label.to_numpy(dtype=np.float32) if task=='classification' else d.pAffinity.to_numpy(dtype=np.float32)
        ix={s:np.flatnonzero(d.split==s) for s in ['train','validation','test']}
        assert d.groupby('scaffold').split.nunique().max()==1
        assert all(len(i)>0 for i in ix.values())
        if task=='classification': assert all(len(set(y[i]))==2 for i in ix.values())
        pre=preprocessing(); pre.fit(X[ix['train']]); scaled=pre.transform(X).astype(np.float32)
        joblib.dump(pre,OUT/f'{name}_preprocessor.joblib'); np.save(OUT/f'{name}_scaled.npy',scaled)
        np.savez(OUT/f'{name}_training.npz',y=y,train_idx=ix['train'],validation_idx=ix['validation'],test_idx=ix['test'])
        best=None; candidates=[]
        for complexity in ([7,15] if task=='classification' else [2,3]):
            for n in ([100,250] if task=='classification' else [100,300]):
                if task=='classification':
                    estimator=HistGradientBoostingClassifier(max_iter=n,max_leaf_nodes=complexity,learning_rate=.06,
                       min_samples_leaf=20,l2_regularization=1.,class_weight='balanced',early_stopping=False,random_state=SEED)
                else: estimator=GradientBoostingRegressor(n_estimators=n,max_depth=complexity,learning_rate=.03,min_samples_leaf=5,random_state=SEED)
                pipe=Pipeline([('preprocessing',preprocessing()),('model',estimator)])
                with threadpool_limits(limits=6): pipe.fit(X[ix['train']],y[ix['train']])
                pv=pipe.predict_proba(X[ix['validation']])[:,1] if task=='classification' else pipe.predict(X[ix['validation']])
                val=float(roc_auc_score(y[ix['validation']],pv)) if task=='classification' else float(mean_absolute_error(y[ix['validation']],pv))
                criterion=-val if task=='classification' else val
                row=dict(complexity=complexity,iterations=n,validation_score=val); candidates.append(row)
                if best is None or criterion<best[0]: best=(criterion,pipe,row)
        pipe=best[1]; joblib.dump(pipe,OUT/f'{name}_boosting.joblib')
        p=pipe.predict_proba(X)[:,1] if task=='classification' else pipe.predict(X)
        np.save(OUT/f'{name}_boosting_predictions.npy',p)
        write(OUT/f'{name}_selection.json',dict(metric='ROC_AUC' if task=='classification' else 'MAE',candidates=candidates,selected=best[2]))
        jobs.append(dict(name=name,mode='train',task=task,features=str(OUT/f'{name}_scaled.npy'),data=str(OUT/f'{name}_training.npz'),
                  checkpoint=str(OUT/f'{name}_MLP.pt'),output=str(OUT/f'{name}_MLP_predictions.npy'),audit=str(OUT/f'{name}_GPU_audit.json')))
        report[name]=dict(task=task,n=len(d),split_counts={s:len(i) for s,i in ix.items()},scaffold_overlap=0,
                         limitations=['Random ChEMBL negatives are assumptions; scores are not calibrated activity probabilities'] if task=='classification' else [],models={})
        if name=='jh1_regression': report[name]['limitations']=['Only 295 molecules; single scaffold holdout, limited statistical precision; prior 300-molecule threshold explicitly waived by user']
        if 'wt' in name: report[name]['limitations'].append('WT or mutation-unspecified records after removing explicit V731I; common test has only 23 positives')
        print('BOOSTING_DONE',name,best[2],flush=True)
    write(OUT/'training_GPU_jobs.json',jobs)
    subprocess.run([GPU_PYTHON,'-u',str(BASE/'enhancement_gpu.py'),str(OUT/'training_GPU_jobs.json')],check=True)
    for name,r in report.items():
        d=pd.read_csv(OUT/f'{name}.csv',keep_default_na=False); y=d.label.to_numpy() if r['task']=='classification' else d.pAffinity.to_numpy()
        evaluator=classification_metrics if r['task']=='classification' else regression_metrics
        frames=[]
        for model in ['boosting','MLP']:
            p=np.load(OUT/f'{name}_{model}_predictions.npy')
            r['models'][model]={s:evaluator(y[d.split==s],p[d.split==s]) for s in ['train','validation','test']}
            f=d[['model_smiles','scaffold','split']].copy();f['observed']=y;f['predicted']=p;f['model']=model; frames.append(f)
        pd.concat(frames,ignore_index=True).to_csv(OUT/f'{name}_predictions.csv',index=False,encoding='utf-8-sig')
        key='ROC_AUC' if r['task']=='classification' else 'MAE'
        r['selected_model_on_validation']=sorted(r['models'],key=lambda m:((-1 if r['task']=='classification' else 1)*r['models'][m]['validation'][key],m))[0]
        print('TEST',name,json.dumps({m:v['test'] for m,v in r['models'].items()}),flush=True)
    write(OUT/'new_model_metrics.json',report)

if __name__=='__main__': main()
