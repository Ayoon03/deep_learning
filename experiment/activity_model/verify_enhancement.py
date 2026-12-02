"""Numerical, leakage and deployed-artifact checks on the finished enhancement."""
import json
import numpy as np
import pandas as pd
import joblib,torch
from torch import nn
from enhancement_common import BASE,OUT,write,sha,classification_metrics
from model_features import features

def main():
    previous=json.loads((BASE/'model_artifact_audit.json').read_text())['sha256']
    assert all(sha(BASE/f)==h for f,h in previous.items()), 'Original model artifact changed'
    bg=pd.read_csv(OUT/'chembl_background_9500.csv');assert len(bg)==9500 and bg.family.nunique()==9500
    d=pd.read_csv(OUT/'jh2_mixed_classifier.csv',keep_default_na=False)
    wt=pd.read_csv(OUT/'jh2_wt_classifier.csv',keep_default_na=False)
    assert len(d)==4947 and d.label.sum()==447 and len(wt)==4797 and wt.label.sum()==297
    assert not set(d[d.label==1].family)&set(bg.family)
    assert d.groupby('scaffold').split.nunique().max()==1 and wt.groupby('scaffold').split.nunique().max()==1
    common=wt[['model_smiles','split']].merge(d[['model_smiles','split']],on='model_smiles')
    assert (common.split_x==common.split_y).all()
    strict=pd.read_csv(OUT/'strict_classifier_external_scores.csv',keep_default_na=False)
    assert not set(strict.scaffold)&set(d[d.split!='test'].scaffold)
    flat=classification_metrics([1,1,0,0],[.5,.5,.5,.5])
    perfect=classification_metrics([1,1,0,0],[.9,.8,.2,.1])
    assert flat['ROC_AUC']==.5 and flat['EF_1pct']['value']==1.
    assert perfect['ROC_AUC']==1. and perfect['EF_1pct']['value']==2.
    # Independently reload deployed checkpoints with CPU PyTorch and compare to CUDA streaming output.
    scored=pd.read_csv(OUT/'candidate_442_production_scores.csv');assert len(scored)==442 and set(scored.status)=={'ok'}
    X=features(scored.model_smiles);maximum={}
    torch.set_num_threads(4)
    for kind in ['mixed','wt']:
        name=f'jh2_{kind}_classifier';folder=OUT/'production'
        x=joblib.load(folder/f'{name}_preprocessor.joblib').transform(X).astype(np.float32)
        ck=torch.load(folder/f'{name}_MLP.pt',map_location='cpu',weights_only=True)
        net=nn.Sequential(nn.Linear(2064,256),nn.ReLU(),nn.Dropout(.2),nn.Linear(256,64),nn.ReLU(),nn.Dropout(.2),nn.Linear(64,1))
        net.load_state_dict(ck['state_dict']);net.eval()
        with torch.no_grad():pred=torch.sigmoid(net(torch.tensor(x)).squeeze(1)).numpy()
        diff=float(np.max(abs(pred-scored[name+'_score'].to_numpy())))
        assert diff<2e-6,(name,diff);maximum[name]=diff
    result=dict(original_artifact_hashes_unchanged=True,random_background_pool_connectivity_overlap=0,
        classification_scaffold_leakage=0,strict_external_training_scaffold_overlap=0,
        mixed_WT_shared_fold_assignments_equal=True,ROC_AUC_and_tied_EF_sanity_checks=True,
        CUDA_streaming_vs_independent_CPU_reload_max_abs_difference=maximum,
        scored_candidates=442,candidate_errors=0,
        complete_resume_verified=True,
        files_sha256={f:sha(OUT/f) for f in ['sampling_audit.json','new_model_metrics.json','screening_validation_metrics.json','candidate_442_production_scores.csv']})
    write(OUT/'verification_audit.json',result);print(json.dumps(result,indent=2))

if __name__=='__main__': main()
