"""ADMET-AI inference only, preserving all 14,322 primary candidate rows."""
from pathlib import Path
import datetime, hashlib, importlib.metadata as metadata, json, os, shutil, time
import numpy as np
import pandas as pd
import torch
from admet_ai import ADMETModel
from admet_ai.constants import DEFAULT_ADMET_PATH, DEFAULT_DRUGBANK_PATH, DEFAULT_MODELS_DIR

BASE=Path(__file__).resolve().parent
SOURCE=BASE.parent/'activity_model/candidate_analysis/organic_candidates_with_regression.parquet'

def sha(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as f:
        for b in iter(lambda:f.read(4*1024*1024),b''):h.update(b)
    return h.hexdigest()

def write(path,value):
    temp=path.with_suffix(path.suffix+'.tmp')
    temp.write_text(json.dumps(value,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')
    os.replace(temp,path)

def main():
    torch.set_num_threads(4)
    assert torch.cuda.is_available()
    source=pd.read_parquet(SOURCE)
    assert len(source)==14322 and source.chembl_id.is_unique and source.keep_organic.all()
    unique=source.model_smiles.drop_duplicates().tolist()
    versions={p:metadata.version(p) for p in ['admet-ai','chemprop','torch','rdkit','pandas','numpy','scipy','lightning']}
    model_files=sorted(DEFAULT_MODELS_DIR.rglob('*.pt'))
    signature=dict(input_sha256=sha(SOURCE),versions=versions,
        model_sha256={str(p.relative_to(DEFAULT_MODELS_DIR)):sha(p) for p in model_files},
        drugbank_sha256=sha(DEFAULT_DRUGBANK_PATH),metadata_sha256=sha(DEFAULT_ADMET_PATH),
        model_input='Existing model_smiles; no additional standardization or filtering',batch_size=1024)
    (BASE/'batches').mkdir(exist_ok=True)
    checkpoint=BASE/'checkpoint.json'
    if checkpoint.exists():
        state=json.loads(checkpoint.read_text(encoding='utf-8'))
        assert state['signature']==signature
    else:
        state=dict(signature=signature,completed_unique=0,batches=[],started_utc=datetime.datetime.now(datetime.timezone.utc).isoformat())
        write(checkpoint,state)
    model=ADMETModel(num_workers=0)
    assert model.device=='cuda'
    metadata_table=pd.read_csv(DEFAULT_ADMET_PATH)
    shutil.copyfile(DEFAULT_ADMET_PATH,BASE/'endpoint_metadata_upstream.csv')
    shutil.copyfile(DEFAULT_DRUGBANK_PATH,BASE/'drugbank_approved_reference.csv')
    print('START',json.dumps(dict(rows=len(source),unique_structures=len(unique),device=model.device,
         GPU=torch.cuda.get_device_name(0),drugbank_reference_rows=len(model.drugbank),models=len(model_files))),flush=True)
    started=time.perf_counter()
    for number,start in enumerate(range(0,len(unique),1024)):
        path=BASE/'batches'/f'part-{number:04d}.parquet'
        if number<len(state['batches']):
            assert sha(path)==state['batches'][number]['sha256']
            continue
        smiles=unique[start:start+1024];t=time.perf_counter()
        predictions=model.predict(smiles=smiles)
        assert predictions.index.tolist()==smiles and np.isfinite(predictions.to_numpy()).all()
        predictions.index.name='model_smiles';predictions=predictions.reset_index()
        temp=path.with_suffix('.tmp.parquet');predictions.to_parquet(temp,index=False,compression='zstd');os.replace(temp,path)
        state['batches'].append(dict(file=path.name,rows=len(smiles),sha256=sha(path),seconds=time.perf_counter()-t))
        state['completed_unique']+=len(smiles);write(checkpoint,state)
        print('BATCH_DONE',number+1,state['completed_unique'],len(unique),'seconds',round(time.perf_counter()-t,2),flush=True)
    scores=pd.concat([pd.read_parquet(BASE/'batches'/b['file']) for b in state['batches']],ignore_index=True)
    assert scores.model_smiles.tolist()==unique
    base_columns=[c for c in scores.columns if c!='model_smiles' and not c.endswith('_percentile')]
    percentile_columns=[c for c in scores.columns if c.endswith('_drugbank_approved_percentile')]
    assert len(base_columns)==len(percentile_columns)==len(metadata_table)==52
    assert set(base_columns)==set(metadata_table.id)
    for c in metadata_table.loc[metadata_table.task_type=='classification','id']:
        assert scores[c].between(0,1).all()
    # scipy rank arithmetic can return 100.00000000000001; retain raw values.
    assert scores[percentile_columns].ge(-1e-10).all().all() and scores[percentile_columns].le(100+1e-10).all().all()
    joined=source.merge(scores,on='model_smiles',how='left',validate='many_to_one',sort=False)
    assert len(joined)==14322 and joined.chembl_id.tolist()==source.chembl_id.tolist()
    assert np.isfinite(joined[base_columns+percentile_columns].to_numpy()).all()
    joined.to_parquet(BASE/'candidates_14322_admet.parquet',index=False,compression='zstd')
    joined[['chembl_id','source_row_number','model_smiles']+base_columns+percentile_columns].to_parquet(
        BASE/'admet_predictions.parquet',index=False,compression='zstd')
    joined[['chembl_id','source_row_number']+percentile_columns].to_parquet(BASE/'drugbank_percentiles.parquet',index=False,compression='zstd')
    joined[base_columns].describe(percentiles=[.01,.05,.5,.95,.99]).T.to_csv(BASE/'endpoint_distribution_summary.tsv',sep='\t',encoding='utf-8-sig')
    # Validate percentile semantics against the unmodified reference and scipy's default rank definition.
    from scipy.stats import percentileofscore
    for c in ['hERG','HIA_Hou','Solubility_AqSolDB','LD50_Zhu','Lipinski']:
        for i in [0,len(joined)//2,len(joined)-1]:
            expected=percentileofscore(model.drugbank_atc_filtered[c],joined.iloc[i][c])
            assert np.isclose(expected,joined.iloc[i][c+'_drugbank_approved_percentile'])
    ranges=[]
    for r in metadata_table.itertuples():
        below=int((joined[r.id]<r.minimum).sum());above=int((joined[r.id]>r.maximum).sum())
        if below or above:ranges.append(dict(endpoint=r.id,below_metadata_min=below,above_metadata_max=above))
    audit=dict(signature=signature,input_rows=len(source),predicted_rows=len(joined),unique_structures=len(unique),
        duplicate_parent_rows_restored=len(source)-len(unique),learned_endpoints=sum(len(x) for x in model.task_lists),
        classification_endpoints=int((metadata_table.task_type=='classification').sum()),
        regression_endpoints=int(((metadata_table.task_type=='regression')&(metadata_table.category!='Physicochemical')).sum()),
        RDKit_properties=int((metadata_table.category=='Physicochemical').sum()),total_properties=len(base_columns),
        percentile_columns=len(percentile_columns),drugbank_reference_rows=len(model.drugbank),ATC_filter=None,
        percentile_semantics='Ascending raw prediction percentile among DrugBank approved reference predictions; 100 is a HIGH numerical value, not necessarily good; scipy percentileofscore kind=rank',
        device=model.device,GPU=torch.cuda.get_device_name(0),CUDA=torch.version.cuda,
        no_filtering=True,no_thresholds_applied=True,no_clipping=True,missing_predictions=0,
        percentile_range_tolerance=1e-10,percentile_raw_min=float(scores[percentile_columns].min().min()),
        percentile_raw_max=float(scores[percentile_columns].max().max()),
        raw_predictions_outside_metadata_range=ranges,
        network_status='pip install succeeded; all 10 pretrained checkpoints and DrugBank table bundled in wheel; no additional weight download required',
        input_sha256_unchanged=sha(SOURCE)==signature['input_sha256'],
        output_sha256=sha(BASE/'candidates_14322_admet.parquet'),elapsed_inference_loop_seconds=time.perf_counter()-started,
        batch_seconds_sum=sum(b['seconds'] for b in state['batches']),completed_utc=datetime.datetime.now(datetime.timezone.utc).isoformat())
    write(BASE/'prediction_audit.json',audit)
    state['complete']=True;write(checkpoint,state)
    print('COMPLETE',json.dumps(audit,ensure_ascii=False),flush=True)

if __name__=='__main__':main()
