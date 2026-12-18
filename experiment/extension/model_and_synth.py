from __future__ import annotations
import sys,json,hashlib,platform,warnings
from pathlib import Path
import numpy as np,pandas as pd,sklearn,rdkit
from rdkit import Chem
from rdkit.Chem import RDConfig
from rdkit.Contrib.SA_Score import sascorer
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import roc_auc_score
from scipy.stats import spearmanr
import joblib
ROOT=Path(__file__).resolve().parents[2]
OUT=Path(__file__).resolve().parent
AM=ROOT/'experiment/activity_model'
# The archived upstream SCScore implementation uses np.bool, removed in NumPy 2.
if not hasattr(np,'bool'): np.bool=np.bool_
sys.path.insert(0,str(OUT/'vendor/scscore'))
from standalone_model_numpy import SCScorer
SEED=20261130

def ef_at_fraction(y,scores,fraction=.10):
    y=np.asarray(y,dtype=int); scores=np.asarray(scores,dtype=float)
    k=max(1,int(np.ceil(len(y)*fraction)))
    idx=np.argsort(-scores,kind='stable')[:k]
    prevalence=float(y.mean())
    return {'k':k,'hits':int(y[idx].sum()),'prevalence':prevalence,
            'enrichment_factor':float((y[idx].mean()/prevalence)) if prevalence else None}

def main():
    split=pd.read_csv(AM/'jh2_scaffold_split.csv')
    data=np.load(AM/'jh2_features.npz')
    X=data['X']; y_cont=data['y']; train=data['train_idx']; test=data['test_idx']
    assert len(split)==len(y_cont)==len(X) and np.allclose(split.pAffinity.to_numpy(),y_cont)
    # Prespecified surrogate activity boundary: pAffinity >= 6 (1 uM).
    y=(y_cont>=6.0).astype(int)
    if len(np.unique(y[test]))!=2: raise RuntimeError('Independent test set lacks both classes')
    rf=RandomForestClassifier(n_estimators=500,max_features='sqrt',min_samples_leaf=2,
        class_weight='balanced_subsample',random_state=SEED,n_jobs=-1)
    rf.fit(X[train],y[train]); rfscore=rf.predict_proba(X[test])[:,1]
    scores={'RandomForest_classifier':rfscore}
    warnings.filterwarnings('ignore',category=UserWarning)
    gb=joblib.load(AM/'jh2_gradient_boosting.joblib')
    scores['Existing_gradient_boosting_regressor']=gb.predict(X[test])
    mlp=np.load(AM/'jh2_mlp_predictions.npz')['predictions']
    scores['Existing_CUDA_MLP_regressor']=mlp[test]
    metric={}
    for name,s in scores.items():
        metric[name]={'test_n':int(len(test)),'positives':int(y[test].sum()),
            'activity_definition':'pAffinity >= 6.0 (1 uM)','ROC_AUC':float(roc_auc_score(y[test],s)),
            'EF10':ef_at_fraction(y[test],s)}
    metric['design']={'split_file':'experiment/activity_model/jh2_scaffold_split.csv',
        'split_counts':split.split.value_counts().to_dict(),'train_n':int(len(train)),'test_n':int(len(test)),
        'scaffold_overlap':int(split.groupby('scaffold').split.nunique().gt(1).sum()),
        'features':'existing 2064 features (2048-bit chiral Morgan radius=2 + 16 descriptors)',
        'seed':SEED,'RF_parameters':rf.get_params(deep=False)}
    # Save model and held-out scores; test labels are evaluation-only.
    joblib.dump(rf,OUT/'random_forest_classifier.joblib')
    preds=pd.DataFrame({'row_index':test,'model_smiles':split.iloc[test].model_smiles,
        'scaffold':split.iloc[test].scaffold,'pAffinity':y_cont[test],
        'active_pAffinity_ge_6':y[test]})
    for n,s in scores.items(): preds[n]=s
    preds.to_csv(OUT/'activity_test_predictions.csv',index=False)
    (OUT/'activity_model_metrics.json').write_text(json.dumps(metric,indent=2,allow_nan=False),encoding='utf-8')

    # Train-independent synthetic complexity model scores over the final 5 + 568 pool.
    final=pd.read_csv(ROOT/'experiment/final_selection/final_candidates_5.csv')
    expansion=pd.read_csv(ROOT/'experiment/reinvent4_expansion/final_filter/passed_candidates_report.csv')
    records=[]
    for _,r in final.iterrows(): records.append({'pool':'final5','candidate_id':r.candidate_label,'smiles':r.model_smiles,'SA_score_reported':np.nan})
    for _,r in expansion.iterrows(): records.append({'pool':'REINVENT_passed568','candidate_id':r.generated_id,'smiles':r.smiles,'SA_score_reported':float(r.sa_score)})
    model=SCScorer().restore(str(OUT/'vendor/scscore/model.ckpt-10654.as_numpy.json.gz'))
    for rec in records:
        mol=Chem.MolFromSmiles(rec['smiles'])
        if mol is None: raise ValueError('Invalid SMILES '+str(rec['candidate_id']))
        rec['SA_score_RDKit2026']=float(sascorer.calculateScore(mol))
        rec['SCScore']=float(np.asarray(model.get_score_from_smi(rec['smiles'])[1]).item())
        rec['InChIKey']=Chem.MolToInchiKey(mol)
    df=pd.DataFrame(records)
    df.to_csv(OUT/'synthesis_scores.csv',index=False)
    rho=spearmanr(df.SCScore,df.SA_score_RDKit2026)
    pool_summary={}
    for pool,g in df.groupby('pool'):
        pool_summary[pool]={'n':len(g),'SCScore_mean':float(g.SCScore.mean()),'SCScore_sd':float(g.SCScore.std(ddof=1)),
            'SCScore_min':float(g.SCScore.min()),'SCScore_max':float(g.SCScore.max()),
            'SA_score_RDKit2026_mean':float(g.SA_score_RDKit2026.mean()),
            'SA_score_RDKit2026_sd':float(g.SA_score_RDKit2026.std(ddof=1)),
            'SA_score_RDKit2026_min':float(g.SA_score_RDKit2026.min()),'SA_score_RDKit2026_max':float(g.SA_score_RDKit2026.max())}
    expansion_df=df[df.pool=='REINVENT_passed568']
    sa_compare=expansion_df.SA_score_reported-expansion_df.SA_score_RDKit2026
    synth={'n':len(df),'pool_summary':pool_summary,'spearman_SCScore_vs_SA_score_RDKit2026':{'rho':float(rho.statistic),'pvalue':float(rho.pvalue)},
        'expansion_reported_vs_recomputed_SA_score':{'max_abs_delta':float(sa_compare.abs().max()),'mean_abs_delta':float(sa_compare.abs().mean())},
        'SCScore_model':'Coley et al. SCScore, full_reaxys_model_1024bool, radius-2 1024-bit Morgan; source commit 37090a6aa8220408f572de20224c33c221312d16',
        'Scorer_versions':{'Python':platform.python_version(),'RDKit':rdkit.__version__,'NumPy':np.__version__,'scikit_learn':sklearn.__version__}}
    (OUT/'synthesis_metrics.json').write_text(json.dumps(synth,indent=2,allow_nan=False),encoding='utf-8')
    print(json.dumps({'activity':metric,'synthesis':synth},indent=2,allow_nan=False))
if __name__=='__main__': main()
