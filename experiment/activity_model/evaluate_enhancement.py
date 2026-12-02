"""Screening enrichment, strict holdouts, matched WT comparisons, candidate similarity."""
import json,subprocess
from pathlib import Path
import numpy as np
import pandas as pd
import joblib
from rdkit import Chem,DataStructs
from sklearn.metrics import roc_auc_score
from model_features import features,normalize,scaffold,GENERATOR
from enhancement_common import BASE,OUT,GPU_PYTHON,write,classification_metrics,regression_metrics,sha

def main():
    active=pd.read_csv(OUT/'jh2_mixed_regression.csv',keep_default_na=False)
    background=pd.read_csv(OUT/'evaluation_background_5000.csv',keep_default_na=False)
    candidates=pd.read_csv(BASE.parent/'audit.csv',keep_default_na=False).query("status=='representative'").copy()
    assert len(candidates)==442
    candidates['model_smiles']=candidates.smiles.map(normalize)
    candidates['scaffold']=candidates.model_smiles.map(scaffold)
    benchmarks=pd.DataFrame(json.loads((BASE/'benchmark_structures_and_membership.json').read_text(encoding='utf-8')))
    benchmarks['model_smiles']=benchmarks.smiles
    active['cohort']='known_JH2';background['cohort']='evaluation_background';candidates['cohort']='candidate_442';benchmarks['cohort']='benchmark'
    pool=pd.concat([active,background,candidates,benchmarks],ignore_index=True)
    pool['record_key']=[f'{row.cohort}_{i}' for i,row in pool.iterrows()]
    X=np.concatenate([np.load(OUT/'jh2_mixed_regression_features.npy'),np.load(OUT/'background_features.npy')[4500:],features(candidates.model_smiles),features(benchmarks.model_smiles)])
    np.save(OUT/'screening_evaluation_features.npy',X)
    metadata=pool[['record_key','cohort','model_smiles','scaffold','split','label','pAffinity','n_explicit_mutant_measurements','chembl_id','id','name']].copy()
    jobs=[]
    configs=[('original_jh2',BASE/'jh2_gradient_boosting.joblib',BASE/'jh2_preprocessor.joblib',BASE/'jh2_mlp.pt','regression')]
    for name in ['jh1_regression','jh2_wt_regression','jh2_mixed_classifier','jh2_wt_classifier']:
        configs.append((name,OUT/f'{name}_boosting.joblib',OUT/f'{name}_preprocessor.joblib',OUT/f'{name}_MLP.pt','classification' if name.endswith('classifier') else 'regression'))
    for name,gbpath,prepath,ckpt,task in configs:
        model=joblib.load(gbpath)
        metadata[name+'_boosting']=model.predict_proba(X)[:,1] if task=='classification' else model.predict(X)
        scaled=joblib.load(prepath).transform(X).astype(np.float32)
        fp=OUT/f'{name}_external_scaled.npy';np.save(fp,scaled)
        jobs.append(dict(name=name,mode='predict',features=str(fp),checkpoint=str(ckpt),output=str(OUT/f'{name}_external_MLP.npy')))
    write(OUT/'evaluation_GPU_jobs.json',jobs)
    subprocess.run([GPU_PYTHON,'-u',str(BASE/'enhancement_gpu.py'),str(OUT/'evaluation_GPU_jobs.json')],check=True)
    for name,_,_,_,_ in configs: metadata[name+'_MLP']=np.load(OUT/f'{name}_external_MLP.npy')
    allfps=[GENERATOR.GetFingerprint(Chem.MolFromSmiles(s)) for s in active.model_smiles]
    trainix=np.flatnonzero(active.split=='train'); trainfps=[allfps[i] for i in trainix]
    similarity=[];train_sim=[]; nearest=[]
    for s in pool.model_smiles:
        fp=GENERATOR.GetFingerprint(Chem.MolFromSmiles(s))
        sim=DataStructs.BulkTanimotoSimilarity(fp,allfps);i=int(np.argmax(sim))
        similarity.append(sim[i]);nearest.append(active.iloc[i].model_smiles)
        train_sim.append(max(DataStructs.BulkTanimotoSimilarity(fp,trainfps)))
    metadata['max_Tanimoto_all_447']=similarity
    metadata['nearest_known_active_smiles']=nearest
    metadata['max_Tanimoto_training_312']=train_sim
    metadata.to_csv(OUT/'screening_scores_all_cohorts.csv',index=False,encoding='utf-8-sig')
    metadata[metadata.cohort=='candidate_442'].sort_values('jh2_mixed_classifier_boosting',ascending=False).to_csv(OUT/'candidate_442_scores.csv',index=False,encoding='utf-8-sig')
    metadata[metadata.cohort=='benchmark'].to_csv(OUT/'benchmark_scores.csv',index=False,encoding='utf-8-sig')
    # Existing regressors: requested 447+5000 is diagnostic because some positives were trained on.
    mix=metadata[metadata.cohort.isin(['known_JH2','evaluation_background'])].copy()
    mix['label']=(mix.cohort=='known_JH2').astype(int)
    mix.to_csv(OUT/'requested_447_plus_5000_scores.csv',index=False,encoding='utf-8-sig')
    forbidden=set(active[active.split!='test'].scaffold)
    strict=mix[((mix.cohort=='known_JH2')&(mix.split=='test'))|((mix.cohort=='evaluation_background')&~mix.scaffold.isin(forbidden))]
    strict.to_csv(OUT/'strict_regression_screening_scores.csv',index=False,encoding='utf-8-sig')
    report=dict(original_models={},new_classifiers={},WT_common_test_comparison={},
        limitations=['447+5000 contains training positives: diagnostic, not independent validation',
          'Background labels are assumed, not experimentally confirmed; random library bias can inflate ROC AUC and enrichment',
          'All 447 BindingDB molecules are labeled positive as requested, including 39 with pAffinity<6',
          'Tanimoto uses the same Morgan representation as the learned models; not statistically independent evidence',
          'All-447 similarity on known positives includes self; only training-reference similarity is used for validation'])
    for model in ['boosting','MLP']:
        col='original_jh2_'+model
        report['original_models'][model]=dict(requested_447_plus_5000_including_training_positives=classification_metrics(mix.label,mix[col]),
            strict_test_actives_and_background=classification_metrics(strict.label,strict[col]))
    report['similarity_baseline_strict']=classification_metrics(strict.label,strict.max_Tanimoto_training_312)
    # Both classifiers evaluated on exactly the same WT positives and background subset.
    classdata=pd.read_csv(OUT/'jh2_mixed_classifier.csv',keep_default_na=False)
    excluded=set(classdata[classdata.split!='test'].scaffold)
    ext=mix[((mix.cohort=='known_JH2')&(mix.split=='test'))|((mix.cohort=='evaluation_background')&~mix.scaffold.isin(excluded))].copy()
    wt_external=ext[(ext.cohort=='evaluation_background')|(ext.n_explicit_mutant_measurements==0)]
    ext.to_csv(OUT/'strict_classifier_external_scores.csv',index=False,encoding='utf-8-sig')
    wt_external.to_csv(OUT/'strict_WT_common_external_scores.csv',index=False,encoding='utf-8-sig')
    for name in ['jh2_mixed_classifier','jh2_wt_classifier']:
        report['new_classifiers'][name]={}
        for model in ['boosting','MLP']:
            col=name+'_'+model
            # WT model's own external evaluation excludes variant positives.
            own=wt_external if 'wt' in name else ext
            report['new_classifiers'][name][model]=classification_metrics(own.label,own[col])
            report['WT_common_test_comparison'][col]=classification_metrics(wt_external.label,wt_external[col])
    wta=metadata[(metadata.cohort=='known_JH2')&(metadata.split=='test')&(metadata.n_explicit_mutant_measurements==0)]
    report['WT_common_regression_comparison']={col:regression_metrics(wta.pAffinity,wta[col]) for col in ['original_jh2_boosting','original_jh2_MLP','jh2_wt_regression_boosting','jh2_wt_regression_MLP']}
    # Paired scaffold bootstrap gives uncertainty for mixed-vs-WT AUC on identical observations.
    rng=np.random.default_rng(20261130); groups=[np.asarray(ix) for ix in wt_external.reset_index(drop=True).groupby('scaffold').groups.values()]
    boot={m:[] for m in ['boosting','MLP']}; wt_reset=wt_external.reset_index(drop=True)
    for _ in range(500):
        idx=np.concatenate([groups[j] for j in rng.integers(0,len(groups),len(groups))]); sample=wt_reset.iloc[idx]
        if sample.label.nunique()<2: continue
        for model in boot:
            boot[model].append(float(roc_auc_score(sample.label,sample['jh2_wt_classifier_'+model])-roc_auc_score(sample.label,sample['jh2_mixed_classifier_'+model])))
    report['WT_minus_mixed_AUC_paired_scaffold_bootstrap_95CI']={m:dict(replicates=len(v),lower=float(np.quantile(v,.025)),upper=float(np.quantile(v,.975))) for m,v in boot.items()}
    report['strict_classifier_background_n']=int((ext.cohort=='evaluation_background').sum())
    report['strict_regression_background_n']=int((strict.cohort=='evaluation_background').sum())
    write(OUT/'screening_validation_metrics.json',report)
    print('SCREENING_VALIDATION',json.dumps(report),flush=True)

if __name__=='__main__': main()
