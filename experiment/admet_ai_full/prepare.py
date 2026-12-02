"""Inspect inputs and prepare reference calibration, without GPU predictions."""
import os
for key in ['OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','NUMEXPR_NUM_THREADS','POLARS_MAX_THREADS']:
    os.environ[key]='4'
from importlib import metadata
import importlib.util,shutil
import numpy as np
import pandas as pd
import polars as pl
import pyarrow.parquet as pq
from scipy.stats import percentileofscore
from common import *

def main():
    BASE.mkdir(exist_ok=True)
    for folder in ['batches','inflight','logs','reference']:(BASE/folder).mkdir(exist_ok=True)
    meta=pq.ParquetFile(SOURCE).metadata
    assert meta.num_rows==EXPECTED_ROWS
    source_sha=sha(SOURCE)
    assert source_sha==read(BASE.parent/'activity_model/full_ro5_screen/completion_audit.json')['final_parquet_sha256']
    pkg=Path(importlib.util.find_spec('admet_ai').origin).parent
    reference=pd.read_csv(SELECTED_REFERENCE)
    directions=read(OLD/'endpoint_directions.json')
    endpoints=[r['endpoint'] for r in directions]
    assert len(endpoints)==52 and len(reference)==2579
    assert sha(pkg/'resources/data/drugbank_approved.csv')==sha(OLD/'drugbank_approved_reference.csv')
    for name in ['endpoint_directions.md','endpoint_directions.json','drugbank_approved_reference.csv','endpoint_metadata_upstream.csv']:
        shutil.copyfile(OLD/name,BASE/'reference'/name)
    chosen=[r for r in directions if r['category']!='Physicochemical' and r['preferred_direction'] in ['높음 선호','낮음 선호']]
    percentiles=pd.DataFrame({e:percentile_rank(np.sort(reference[e].to_numpy()),reference[e].to_numpy()) for e in endpoints})
    for endpoint in endpoints:
        vals=reference[endpoint].to_numpy()
        probes=np.r_[vals[:12],np.min(vals)-1,np.max(vals)+1]
        assert np.allclose(percentile_rank(np.sort(vals),probes),[percentileofscore(vals,x,kind='rank') for x in probes],atol=1e-12,rtol=1e-12)
    # Synthetic ties, out-of-range scores and NaN exercise the optimized formula.
    tied=np.array([0.,0.,1.,1.,1.,2.]);probes=np.array([-1.,0.,.5,1.,2.,3.,np.nan])
    assert np.allclose(percentile_rank(tied,probes),[percentileofscore(tied,x,kind='rank') for x in probes],equal_nan=True)
    adverse=pd.DataFrame({r['endpoint']:percentiles[r['endpoint']] if r['preferred_direction']=='낮음 선호' else 100-percentiles[r['endpoint']] for r in chosen})
    worst=adverse.max(axis=1).to_numpy()
    curve=[]
    for coverage in np.arange(.50,1.001,.01):
        cutoff=float(np.quantile(worst,min(float(coverage),1),method='higher'))
        curve.append(dict(target_reference_retention=float(coverage),worst_adverse_percentile_cutoff=cutoff,
            observed_reference_retained=int((worst<=cutoff+1e-10).sum()),reference_rows=len(reference)))
    pd.DataFrame(curve).to_csv(BASE/'reference/coverage_calibration_curve.tsv',sep='\t',index=False,encoding='utf-8-sig')
    refout=reference[['id','name','smiles']].copy()
    for e in endpoints:refout[e+'_drugbank_approved_percentile']=percentiles[e]
    refout['worst_directional_percentile']=worst
    refout.to_parquet(BASE/'reference/approved_reference_percentiles.parquet',index=False,compression='zstd')
    write(BASE/'filter_policy.pending.json',dict(status='awaiting_user_coverage_levels',reference_rows=len(reference),
        proposed_method='Calibrate a joint worst-adverse-percentile threshold to the user-selected fraction of approved reference drugs retained.',
        endpoint_scope='Learned endpoints with a definite high/low preference in the unchanged endpoint direction table; context-dependent endpoints and RDKit properties are reported only.',
        selected_endpoints=chosen,strictness_levels=None,not_a_clinical_safety_threshold=True,
        ties='Inclusive cutoffs may preserve slightly more than the requested reference fraction',
        unknown_predictions='Keep rows, label ADMET eligibility unknown; never silently treat unknown as a passing result'))
    counts=pl.scan_parquet(SOURCE).select(pl.len().alias('rows'),(pl.col('jh2_mixed_classifier_score')>=.1).sum().alias('activity_pass')).collect().to_dicts()[0]
    assert counts=={'rows':EXPECTED_ROWS,'activity_pass':14466}
    versions={name:metadata.version(name) for name in ['admet-ai','chemprop','torch','rdkit','numpy','pandas','pyarrow','polars','scipy','psutil']}
    signature=dict(source_sha256=source_sha,source_rows=EXPECTED_ROWS,versions=versions,
        models={str(p.relative_to(pkg/'resources/models')):sha(p) for p in sorted((pkg/'resources/models').rglob('*.pt'))},
        bundled_drugbank_sha256=sha(pkg/'resources/data/drugbank_approved.csv'),
        drugbank_sha256=sha(SELECTED_REFERENCE),drugbank_rows=len(reference),
        reference_identity_source=read(BASE/'reference/reference_download.json'),
        endpoint_directions_sha256=sha(OLD/'endpoint_directions.json'),batch_rows=BATCH_SIZE,microbatch_rows=MICRO_SIZE,
        cpu_limit=CPU_LIMIT,model_input='Existing model_smiles; no new normalization, filtering or stereochemistry changes',
        percentile_method='Ascending scipy percentileofscore(kind=rank), exact searchsorted implementation',
        raw_and_percentile_endpoints=52,all_failures_retained=True,FP_precision='Original full-precision model execution; float64 output storage')
    existing=BASE/'input_manifest.json'
    if existing.exists():assert read(existing)==signature,'Input/configuration changed; use a separate output directory'
    write(existing,signature)
    write(BASE/'preflight.json',dict(created_utc=utc(),input_counts=counts,organic_activity_candidates=14322,
        disk_free_bytes=shutil.disk_usage(PROJECT).free,reference_rows=len(reference),learned_monotonic_filter_endpoints=len(chosen),
        percentile_equivalence_checks='passed: all 52 endpoints, ties, below/above reference, NaN',
        docking_gate='waived_by_user_no_docking_this_task',benchmark='not_started',full_prediction='not_started'))
    print('PREPARED',counts,'reference',len(reference),'filter endpoints',len(chosen),'free GiB',round(shutil.disk_usage(PROJECT).free/GIB,1))

if __name__=='__main__':main()
