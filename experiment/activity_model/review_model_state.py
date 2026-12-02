"""Inventory all saved predictors and compare identical cohorts without hiding training overlap."""
from pathlib import Path
import json,subprocess,datetime,math
import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
import joblib
from sklearn.metrics import roc_auc_score
from model_features import features
from enhancement_common import BASE,GPU_PYTHON,classification_metrics,sha,write

ENH=BASE/'enhancement';PROD=ENH/'production';OUT=BASE/'model_review';OUT.mkdir(exist_ok=True)

def make_inventory():
    definitions=[
        ('JH2_mixed_regression','JH2 혼합 회귀',BASE,ENH/'jh2_mixed_regression.csv','regression',False),
        ('JH1_regression','JH1 회귀',ENH,ENH/'jh1_regression.csv','regression',False),
        ('JH2_WT_regression','JH2 WT 회귀',ENH,ENH/'jh2_wt_regression.csv','regression',False),
        ('JH2_mixed_classifier_eval','JH2 혼합 분류 · 검증용',ENH,ENH/'jh2_mixed_classifier.csv','classification',False),
        ('JH2_WT_classifier_eval','JH2 WT 분류 · 검증용',ENH,ENH/'jh2_wt_classifier.csv','classification',False),
        ('JH2_mixed_classifier_production','JH2 혼합 분류 · 전체 재학습',PROD,ENH/'jh2_mixed_classifier.csv','classification',True),
        ('JH2_WT_classifier_production','JH2 WT 분류 · 전체 재학습',PROD,ENH/'jh2_wt_classifier.csv','classification',True)]
    entries=[];datasets={}
    for family,label,folder,datafile,task,production in definitions:
        d=pd.read_csv(datafile,keep_default_na=False);fit=d if production else d[d.split=='train'];datasets[family]=(d,fit)
        if family=='JH2_mixed_regression':
            paths={'boosting':BASE/'jh2_gradient_boosting.joblib','MLP':BASE/'jh2_mlp.pt'};pre=BASE/'jh2_preprocessor.joblib'
        else:
            stem={'JH1_regression':'jh1_regression','JH2_WT_regression':'jh2_wt_regression'}.get(family,
                 'jh2_wt_classifier' if 'WT' in family else 'jh2_mixed_classifier')
            paths={m:folder/f'{stem}_{m}{".pt" if m=="MLP" else ".joblib"}' for m in ['boosting','MLP']}
            pre=folder/f'{stem}_preprocessor.joblib'
        for algorithm,path in paths.items():
            entries.append(dict(model_id=family+'_'+algorithm,family=family,label=label,algorithm=algorithm,
                task=task,phase='production_refit' if production else 'heldout_evaluation',target_domain='JH1' if family=='JH1_regression' else 'JH2',
                dataset_rows=len(d),fit_rows=len(fit),validation_rows=0 if production else int((d.split=='validation').sum()),
                test_rows=0 if production else int((d.split=='test').sum()),
                fit_positive_rows=int(fit.label.sum()) if task=='classification' else None,
                fit_assumed_negative_rows=int((fit.label==0).sum()) if task=='classification' else 0,
                data_source='BindingDB P29597 pAffinity medians'+(' + random ChEMBL 37 assumed negatives' if task=='classification' else ''),
                checkpoint=str(path.relative_to(BASE)),checkpoint_sha256=sha(path),preprocessor=str(pre.relative_to(BASE)),
                dataset=str(datafile.relative_to(BASE)),
                used_for_2501912='main' if family=='JH2_mixed_classifier_production' and algorithm=='MLP' else
                   'WT_companion' if family=='JH2_WT_classifier_production' and algorithm=='MLP' else False,
                eligible_for_independent_JH2_comparison=not production and family!='JH1_regression'))
    d=pd.read_csv(ENH/'jh2_mixed_classifier.csv',keep_default_na=False);fit=d[d.split=='train']
    family='descriptor_control';datasets[family]=(d,fit);path=ENH/'descriptor_only_baseline.joblib'
    entries.append(dict(model_id=family,family=family,label='물성만 사용하는 대조 모델',algorithm='logistic_regression',task='classification',
        phase='control',target_domain='JH2',dataset_rows=len(d),fit_rows=len(fit),validation_rows=742,test_rows=743,
        fit_positive_rows=312,fit_assumed_negative_rows=3150,data_source='BindingDB JH2 + random ChEMBL 37 assumed negatives',
        checkpoint=str(path.relative_to(BASE)),checkpoint_sha256=sha(path),preprocessor=None,dataset='enhancement/jh2_mixed_classifier.csv',
        used_for_2501912=False,eligible_for_independent_JH2_comparison=False))
    # Ensure inventory did not silently omit a saved predictor (preprocessors are not predictors).
    actual={str(p.relative_to(BASE)) for p in BASE.rglob('*') if p.suffix in ['.pt','.joblib'] and 'preprocessor' not in p.name}
    assert actual=={e['checkpoint'] for e in entries}
    return entries,datasets

def drug_rank(scores,drug_score):
    scores=np.asarray(scores,dtype=float);value=float(drug_score)
    higher=int((scores>value).sum());equal=int((scores==value).sum())
    return dict(score=value,rank_min=higher+1,rank_max=higher+equal+1,rank_mid=higher+1+equal/2,
                denominator=len(scores)+1,comparison_molecules=len(scores),strictly_higher=higher,tied_existing=equal,
                convention='Append deucravacitinib to 5447 comparison molecules; high score first; tied rank range')

def main():
    inventory,datasets=make_inventory()
    original=pd.read_csv(ENH/'screening_scores_all_cohorts.csv',keep_default_na=False)
    chosen=original.cohort.isin(['known_JH2','evaluation_background'])
    deuc=(original.cohort=='benchmark')&(original.name=='deucravacitinib')
    assert chosen.sum()==5447 and deuc.sum()==1
    source_indices=np.concatenate([np.flatnonzero(chosen),np.flatnonzero(deuc)])
    cohort=original.iloc[source_indices][['record_key','cohort','model_smiles','scaffold','split','n_explicit_mutant_measurements','name']].reset_index(drop=True)
    cohort['label']=(cohort.cohort=='known_JH2').astype(int);cohort.loc[cohort.cohort=='benchmark','label']=1
    assert len(cohort)==5448 and cohort.model_smiles.nunique()==5448
    X=np.load(ENH/'screening_evaluation_features.npy')[source_indices]
    # Independently regenerate a deterministic sample to validate cached row/feature alignment.
    checked=np.unique(np.r_[np.linspace(0,5446,24,dtype=int),5447])
    assert np.allclose(features(cohort.iloc[checked].model_smiles),X[checked],rtol=1e-6,atol=1e-6)
    write(OUT/'feature_cache_verification.json',dict(rows_checked=len(checked),all_matched=True,
           source_features_sha256=sha(ENH/'screening_evaluation_features.npy'),background_sha256=sha(ENH/'evaluation_background_5000.csv')))
    jobs=[]
    for entry in inventory:
        mid=entry['model_id'];path=BASE/entry['checkpoint']
        if entry['algorithm']=='MLP':
            pre=joblib.load(BASE/entry['preprocessor']);scaled=pre.transform(X).astype(np.float32)
            name=OUT/f'{mid}_scaled.npy';np.save(name,scaled)
            jobs.append(dict(mode='predict',name=mid,features=str(name),checkpoint=str(path),output=str(OUT/f'{mid}_scores.npy')))
        else:
            model=joblib.load(path);matrix=X[:,2048:] if entry['family']=='descriptor_control' else X
            pred=model.predict_proba(matrix)[:,1] if entry['task']=='classification' else model.predict(matrix)
            cohort[mid]=pred
    write(OUT/'GPU_inference_jobs.json',jobs)
    subprocess.run([GPU_PYTHON,'-u',str(BASE/'enhancement_gpu.py'),str(OUT/'GPU_inference_jobs.json')],check=True)
    for job in jobs:cohort[job['name']]=np.load(job['output'])
    write(OUT/'model_inventory.json',inventory)
    # A common strict cohort for all heldout JH2 checkpoints, excluding BOTH training
    # and model-selection scaffold sets. Refit checkpoints have no independent positives here.
    forbidden=set()
    for family,(d,fit) in datasets.items():
        if family not in ['JH1_regression','descriptor_control'] and 'production' not in family:
            forbidden.update(d[d.split!='test'].scaffold)
    common=((cohort.cohort=='known_JH2')&(cohort.split=='test'))|((cohort.cohort=='evaluation_background')&~cohort.scaffold.isin(forbidden))
    assert not set(cohort[common].scaffold)&forbidden
    assert int(cohort.loc[common,'label'].sum())==68
    cohort['common_JH2_holdout']=common
    results=[];short=[]
    for entry in inventory:
        mid=entry['model_id'];d,fit=datasets[entry['family']]
        train_structures=set(fit.model_smiles);train_scaffolds=set(fit.scaffold)
        develop_scaffolds=set(d.scaffold) if entry['phase']=='production_refit' else set(d[d.split!='test'].scaffold)
        full=cohort.iloc[:5447];positive=full[full.label==1]
        entry['mixture_positive_exact_fit_overlap']=int(positive.model_smiles.isin(train_structures).sum())
        entry['mixture_positive_fit_scaffold_overlap']=int(positive.scaffold.isin(train_scaffolds).sum())
        entry['deucravacitinib_in_fit']=bool(cohort.iloc[-1].model_smiles in train_structures)
        entry['deucravacitinib_scaffold_in_fit']=bool(cohort.iloc[-1].scaffold in train_scaffolds)
        fullmetrics=classification_metrics(full.label,full[mid]);rank=drug_rank(full[mid],cohort.iloc[-1][mid])
        result=dict(model_id=mid,requested_mixture=fullmetrics,deucravacitinib_rank=rank,
             mixture_positive_exact_fit_overlap=entry['mixture_positive_exact_fit_overlap'],
             mixture_positive_fit_scaffold_overlap=entry['mixture_positive_fit_scaffold_overlap'],
             independent_for_JH2_model_selection=entry['eligible_for_independent_JH2_comparison'],
             target_warning='JH1 potency on JH2 labels is diagnostic only, not a JH2/selectivity validation' if entry['target_domain']=='JH1' else None)
        if entry['eligible_for_independent_JH2_comparison']:
            assert not set(cohort[common].scaffold)&develop_scaffolds
            result['common_independent_JH2_holdout']=classification_metrics(cohort.loc[common,'label'],cohort.loc[common,mid])
            result['deucravacitinib_common_holdout_rank']=drug_rank(cohort.loc[common,mid],cohort.iloc[-1][mid])
        results.append(result)
        short.append(dict(model_id=mid,label=entry['label'],algorithm=entry['algorithm'],phase=entry['phase'],
            fit_rows=entry['fit_rows'],fit_positive_overlap=entry['mixture_positive_exact_fit_overlap'],
            AUC=fullmetrics['ROC_AUC'],EF_1pct=fullmetrics['EF_1pct']['value'],EF_5pct=fullmetrics['EF_5pct']['value'],
            deucravacitinib_rank_min=rank['rank_min'],deucravacitinib_rank_max=rank['rank_max'],
            deucravacitinib_rank_denominator=rank['denominator'],deucravacitinib_score=rank['score'],
            common_holdout_AUC=result.get('common_independent_JH2_holdout',{}).get('ROC_AUC')))
    requested_best=max(results,key=lambda r:r['requested_mixture']['ROC_AUC'])
    eligible=[r for r in results if r['independent_for_JH2_model_selection']]
    independent_best=max(eligible,key=lambda r:r['common_independent_JH2_holdout']['ROC_AUC'])
    rankorder=sorted(eligible,key=lambda r:-r['common_independent_JH2_holdout']['ROC_AUC'])
    # Paired scaffold bootstrap for the best versus the currently deployed model's evaluation counterpart.
    current_id='JH2_mixed_classifier_eval_MLP';best_id=independent_best['model_id']
    test=cohort[common].reset_index(drop=True);groups=[np.array(ix) for ix in test.groupby('scaffold').groups.values()]
    rng=np.random.default_rng(20261130);delta=[]
    for _ in range(500):
        ix=np.concatenate([groups[i] for i in rng.integers(0,len(groups),len(groups))]);s=test.iloc[ix]
        if s.label.nunique()<2:continue
        delta.append(float(roc_auc_score(s.label,s[best_id])-roc_auc_score(s.label,s[current_id])))
    # Verify exact identities of the two checkpoints used in the full Ro5 run.
    fullstate=json.loads((BASE/'full_ro5_screen/checkpoint.json').read_text(encoding='utf-8'))
    for file,checksum in fullstate['signature']['model_sha256'].items():assert sha(PROD/file)==checksum
    completion=json.loads((BASE/'full_ro5_screen/completion_audit.json').read_text(encoding='utf-8'))
    assert sha(BASE/'full_ro5_screen/ro5_activity_scores.parquet')==completion['final_parquet_sha256']
    decision=dict(highest_requested_mixture_model=requested_best['model_id'],highest_requested_mixture_AUC=requested_best['requested_mixture']['ROC_AUC'],
        requested_mixture_warning='Contains training positives, especially all 447 for full mixed refits; not suitable alone for model selection',
        highest_common_independent_model=best_id,highest_common_independent_AUC=independent_best['common_independent_JH2_holdout']['ROC_AUC'],
        common_cohort=dict(positives=int(test.label.sum()),background=int((test.label==0).sum()),scaffold_overlap_with_JH2_training_and_validation=0),
        currently_used_primary='JH2_mixed_classifier_production_MLP',currently_used_secondary='JH2_WT_classifier_production_MLP',
        current_evaluation_counterpart=current_id,
        current_primary_score_column='jh2_mixed_classifier_score',
        recommended_score_column_by_common_independent_AUC='jh2_wt_classifier_score' if 'WT_classifier' in best_id else 'jh2_mixed_classifier_score',
        recommendation_scope='Retrospective numerical AUC leader; not statistically established superiority. Both columns already exist for all Ro5 rows.',
        independent_winner_differs_from_current_family=best_id!=current_id,
        best_minus_current_AUC_bootstrap95CI=dict(lower=float(np.quantile(delta,.025)),upper=float(np.quantile(delta,.975)),replicates=len(delta)),
        full_screen_checkpoint_hashes_verified=True,full_screen_parquet_hash_verified=True,full_screen_rows=completion['total_rows'],
        no_training_or_rescoring_performed=True)
    write(OUT/'model_inventory.json',inventory)
    write(OUT/'validation_metrics.json',dict(created_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),
        requested_cohort=dict(active=447,random_ChEMBL=5000,total=5447,drug_added_only_for_rank=True,rank_denominator=5448),
        results=results,decision=decision,limitations=['Random ChEMBL background assumed inactive, not experimentally verified',
            'Training-positive overlap differs by checkpoint; full-mixture AUC is a diagnostic',
            'JH1 score targets a different domain and cannot determine the best JH2 screening model',
            'One common scaffold holdout; selecting by these test results is a retrospective comparison, not a new independent validation']))
    pq.write_table(pa.Table.from_pandas(cohort,preserve_index=False),OUT/'all_model_scores.parquet',compression='zstd')
    pq.write_table(pa.Table.from_pylist(short),OUT/'comparison_table.parquet',compression='zstd')
    print(pd.DataFrame(short).drop(columns=['label','fit_rows','deucravacitinib_score']).to_string(index=False),flush=True)
    print('DECISION',json.dumps(decision),flush=True)

if __name__=='__main__':main()
