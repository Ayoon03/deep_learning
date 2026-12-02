"""Reproducible scaffold-held-out BindingDB JH2 regression; no random molecule split."""
from pathlib import Path
import hashlib, json, datetime, subprocess, sys, platform
import numpy as np
import pandas as pd
import joblib, sklearn, rdkit
from rdkit import Chem, DataStructs
from scipy.stats import spearmanr
from sklearn.ensemble import GradientBoostingRegressor
from sklearn.metrics import mean_absolute_error, r2_score
from sklearn.compose import ColumnTransformer
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import Pipeline
from model_features import normalize,no_isotope_stereo,scaffold,features,DESCRIPTORS,GENERATOR

ROOT=Path(__file__).resolve().parent
SEED=20261130
GPU_PYTHON=Path('C:/Users/DS/miniconda3/envs/reinvent4/python.exe')

def write(name,obj):
    (ROOT/name).write_text(json.dumps(obj,indent=2,ensure_ascii=False,allow_nan=False),encoding='utf-8')

def metrics(y,pred):
    rho=float(spearmanr(y,pred).statistic) if np.ptp(pred)>0 else float('nan')
    return dict(n=len(y),MAE=float(mean_absolute_error(y,pred)),R2=float(r2_score(y,pred)),
                Spearman=rho if np.isfinite(rho) else None)

def main():
    counts=json.loads((ROOT/'bindingdb_counts.json').read_text())
    if counts['by_domain']['JH2']['unique_molecules']<300: raise RuntimeError('JH2 below 300; training prohibited')
    allmed=pd.read_csv(ROOT/'molecule_medians.csv',keep_default_na=False)
    raw=pd.read_csv(ROOT/'activities_raw.csv',keep_default_na=False)
    data=allmed[allmed.domain=='JH2'].sort_values('model_smiles').reset_index(drop=True)
    data['scaffold']=data.model_smiles.map(scaffold)
    pubchem=json.loads((ROOT/'raw/deucravacitinib_pubchem.json').read_text())['PropertyTable']['Properties'][0]
    with (ROOT.parent/'receptor/8S9A_ZSB_A901.sdf').open('rb') as handle:
        tak=next(m for m in Chem.ForwardSDMolSupplier(handle,removeHs=True) if m is not None)
    # RCSB CCD ZSB provides matching stereochemical identity for TAK-279.
    assert Chem.MolToInchiKey(tak)=='BWINBHTTZLVXGT-NVXWUHKLSA-N'
    benchmarks=[dict(name='deucravacitinib',smiles=normalize(pubchem['SMILES']),
                     source_url='https://pubchem.ncbi.nlm.nih.gov/compound/134821691',
                     verification_url='https://gsrs.ncats.nih.gov/ginas/app/beta/substances/N0A21N6RAU'),
                dict(name='TAK-279',smiles=normalize(tak),source_url='https://www.rcsb.org/ligand/ZSB',
                     structure_file='../receptor/8S9A_ZSB_A901.sdf')]
    assert Chem.MolToInchiKey(Chem.MolFromSmiles(benchmarks[0]['smiles']))==pubchem['InChIKey']
    for b in benchmarks: b['scaffold']=scaffold(b['smiles']); b['InChIKey']=Chem.MolToInchiKey(Chem.MolFromSmiles(b['smiles']))
    # Benchmark scaffold assignment uses structure only, never its activity or desired rank.
    held={b['scaffold'] for b in benchmarks}
    data['split']=''
    data.loc[data.scaffold.isin(held),'split']='test'
    groups=data[data.split==''].groupby('scaffold').groups
    order=sorted(groups,key=lambda k:(-len(groups[k]),hashlib.sha256((str(SEED)+k).encode()).hexdigest()))
    train_target=int(.70*len(data)); val_target=int(.15*len(data))
    for key in order:
        idx=list(groups[key]); size=len(idx)
        if int((data.split=='train').sum())+size<=train_target: split='train'
        elif int((data.split=='validation').sum())+size<=val_target: split='validation'
        else: split='test'
        data.loc[idx,'split']=split
    indices={s:np.where(data.split==s)[0] for s in ['train','validation','test']}
    assert all(len(v)>=20 for v in indices.values())
    assert data.groupby('scaffold').split.nunique().max()==1
    assert not set(data[data.split=='train'].scaffold)&held
    data.to_csv(ROOT/'jh2_scaffold_split.csv',index=False,encoding='utf-8-sig')
    print('SPLIT', {s:len(i) for s,i in indices.items()}, 'scaffolds',data.scaffold.nunique(),flush=True)
    # Matching exact structures and looser isotope/stereo-free connectivity are reported separately.
    raw_family=raw.model_smiles.map(lambda s:no_isotope_stereo(s) if s else '')
    for b in benchmarks:
        exact=raw[raw.model_smiles==b['smiles']]
        family=raw[raw_family==no_isotope_stereo(b['smiles'])]
        matched=data[data.model_smiles==b['smiles']]
        b.update(present_in_download=bool(len(exact)),exact_download_rows=len(exact),
                 download_domains=sorted(exact.domain.unique().tolist()),
                 exact_monomer_ids=sorted(exact.monomer_id.astype(str).unique().tolist()),
                 isotope_stereo_agnostic_download_rows=len(family),
                 isotope_stereo_agnostic_monomer_ids=sorted(family.monomer_id.astype(str).unique().tolist()),
                 present_in_aggregated_JH2=bool(len(matched)),
                 included_in_training=bool((matched.split=='train').any()),
                 included_in_validation=bool((matched.split=='validation').any()),
                 exact_dataset_split=matched.split.tolist(),
                 benchmark_scaffold_molecules_held_out=int((data.scaffold==b['scaffold']).sum()))
    write('benchmark_structures_and_membership.json',benchmarks)
    X=features(data.model_smiles); Xb=features([b['smiles'] for b in benchmarks]); y=data.pAffinity.to_numpy(dtype=np.float32)
    # ColumnTransformer returns 16 scaled descriptors followed by 2048 unscaled fingerprint bits.
    pre=ColumnTransformer([('descriptors',StandardScaler(),list(range(2048,2064)))],remainder='passthrough')
    Xs=pre.fit_transform(X[indices['train']])
    Xscaled=pre.transform(X).astype(np.float32); Xbscaled=pre.transform(Xb).astype(np.float32)
    joblib.dump(pre,ROOT/'jh2_preprocessor.joblib')
    np.savez_compressed(ROOT/'jh2_features.npz',X=X,X_scaled=Xscaled,Xb=Xb,Xb_scaled=Xbscaled,y=y,
                        train_idx=indices['train'],validation_idx=indices['validation'],test_idx=indices['test'])
    write('feature_schema.json',dict(morgan=dict(radius=2,bits=2048,includeChirality=True),
          descriptors=DESCRIPTORS,total_features=X.shape[1],normalization='RDKit FragmentParent then Uncharger; preserve stereo/isotopes',
          preprocessing='StandardScaler fitted on train descriptors only; fingerprint bits unchanged',
          transformed_order='16 descriptors, then 2048 Morgan bits',seed=SEED,
          versions=dict(python=platform.python_version(),rdkit=rdkit.__version__,sklearn=sklearn.__version__,numpy=np.__version__)))
    tuning=[]; best=None
    # Validation-only selection: the test set is never used to choose parameters or epochs.
    for depth in [2,3]:
        for estimators in [100,300]:
            model=Pipeline([('preprocessing',ColumnTransformer([('descriptors',StandardScaler(),list(range(2048,2064)))],remainder='passthrough')),
                            ('regressor',GradientBoostingRegressor(n_estimators=estimators,max_depth=depth,
                             learning_rate=.03,min_samples_leaf=5,loss='squared_error',random_state=SEED))])
            model.fit(X[indices['train']],y[indices['train']])
            val=float(mean_absolute_error(y[indices['validation']],model.predict(X[indices['validation']])))
            tuning.append(dict(max_depth=depth,n_estimators=estimators,validation_MAE=val))
            if best is None or val<best[0]: best=(val,model,tuning[-1])
    gb=best[1]; joblib.dump(gb,ROOT/'jh2_gradient_boosting.joblib')
    write('gradient_boosting_selection.json',dict(candidates=tuning,selected=best[2]))
    print('GB_SELECTED',best[2],flush=True)
    subprocess.run([str(GPU_PYTHON),'-u',str(ROOT/'train_mlp_gpu.py')],check=True,cwd=str(ROOT))
    mlp=np.load(ROOT/'jh2_mlp_predictions.npz')
    predictions={'gradient_boosting':gb.predict(X),'MLP_GPU':mlp['predictions']}
    benchpred={'gradient_boosting':gb.predict(Xb),'MLP_GPU':mlp['benchmark_predictions']}
    report=dict(source='BindingDB P29597 linked TSV snapshots + 202611 assay descriptions',
                created_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),
                target='human TYK2 (UniProt P29597)',outcome='median pAffinity = 9-log10(value_nM)',
                counts=counts['by_domain'],split=dict(method='Bemis-Murcko; largest groups first; deterministic hashed tie-breaking; benchmark scaffolds forced to test',
                seed=SEED,intended_fractions=[.70,.15,.15],n_molecules={s:len(i) for s,i in indices.items()},
                n_scaffolds={s:int(data.iloc[i].scaffold.nunique()) for s,i in indices.items()},
                scaffold_overlap_between_splits=0),domains={'JH2':{'models':{}},'JH1':dict(status='skipped',unique_molecules=295,reason='fewer than 300 unique eligible molecules')},
                limitations=['Partial pre-generated BindingDB snapshot, not all current database records',
                             'JH2 includes 150 explicitly annotated V731I mutant measurements; WT/unspecified-only unique count is 297',
                             'Assay endpoints/constructs differ; pAffinity is a pooled surrogate, not a direct clinical potency estimate',
                             'One scaffold holdout; no guarantee of successful prediction for new chemotypes'])
    report['median_train_baseline']=metrics(y[indices['test']],np.repeat(np.median(y[indices['train']]),len(indices['test'])))
    scatter=[]; ranked=[]
    trainfps=[GENERATOR.GetFingerprint(Chem.MolFromSmiles(s)) for s in data.iloc[indices['train']].model_smiles]
    for modelname,pred in predictions.items():
        result={s:metrics(y[idx],pred[idx]) for s,idx in indices.items()}
        report['domains']['JH2']['models'][modelname]=result
        frame=data[['model_smiles','scaffold','split','pAffinity','n_explicit_mutant_measurements']].copy()
        frame=frame.rename(columns={'pAffinity':'observed_pAffinity'})
        frame['model']=modelname; frame['predicted_pAffinity']=pred; scatter.append(frame)
        ref=pred[indices['test']]
        for b,p in zip(benchmarks,benchpred[modelname]):
            p=float(p); greater=int((ref>p+1e-7).sum()); equal=int(np.isclose(ref,p,rtol=0,atol=1e-7).sum())
            bf=GENERATOR.GetFingerprint(Chem.MolFromSmiles(b['smiles']))
            ranked.append(dict(name=b['name'],model=modelname,predicted_pAffinity=p,
                percentile_reference='held-out JH2 test predictions from same model',reference_n=len(ref),
                top_percent=100*(greater+.5*equal)/len(ref),fraction_strictly_above_percent=100*greater/len(ref),
                rank_if_appended=greater+1,max_train_Morgan_Tanimoto=max(DataStructs.BulkTanimotoSimilarity(bf,trainfps)),
                present_in_download=b['present_in_download'],present_in_aggregated_JH2=b['present_in_aggregated_JH2'],
                included_in_training=b['included_in_training']))
    allscatter=pd.concat(scatter,ignore_index=True)
    allscatter.to_csv(ROOT/'predictions_all_splits.csv',index=False,encoding='utf-8-sig')
    allscatter[allscatter.split=='test'].to_csv(ROOT/'predicted_vs_observed.csv',index=False,encoding='utf-8-sig')
    pd.DataFrame(ranked).to_csv(ROOT/'benchmark_predictions.csv',index=False,encoding='utf-8-sig')
    report['benchmarks']=ranked
    report['GPU']=json.loads((ROOT/'mlp_training_audit.json').read_text())['GPU']
    report['input_sha256']={f:hashlib.sha256((ROOT/f).read_bytes()).hexdigest() for f in ['bindingdb_P29597.tsv','molecule_medians.csv','jh2_scaffold_split.csv']}
    write('metrics.json',report)
    counts['model_training_started']=True
    counts['models_trained']=['JH2 gradient boosting','JH2 CUDA MLP']; counts['JH1_training_skipped']=True
    write('bindingdb_counts.json',counts)
    print('TEST_RESULTS',json.dumps({k:v['test'] for k,v in report['domains']['JH2']['models'].items()}),flush=True)
    print('BENCHMARKS',json.dumps(ranked),flush=True)

if __name__=='__main__': main()
