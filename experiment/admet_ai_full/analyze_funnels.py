"""Compare fixed filters in both orders. No new model inference."""
import os
for key in ['OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','POLARS_MAX_THREADS']:os.environ[key]='4'
from common import *
import argparse,math
import numpy as np
import pandas as pd
import polars as pl

def configure(coverages):
    assert len(coverages)==3 and 1>=coverages[0]>coverages[1]>coverages[2]>0
    template=read(BASE/'filter_policy.pending.json')
    ref=pd.read_parquet(BASE/'reference/approved_reference_percentiles.parquet')
    values=ref.worst_directional_percentile.to_numpy()
    levels=[]
    for name,c in zip(['loose','normal','strict'],coverages):
        cutoff=float(np.quantile(values,c,method='higher'))
        levels.append(dict(name=name,target_reference_retention=c,adverse_percentile_upper_bound=cutoff,
            toxicity_max_percentile=cutoff,absorption_min_percentile=100-cutoff,
            actual_reference_retained=int((values<=cutoff+1e-10).sum()),reference_total=len(values)))
    template.update(status='configured_from_user_choice',strictness_levels=levels,configured_utc=utc(),
        coverage_source='Explicit user choice passed as --set-coverage; no ADMET probability cutoff invented')
    write(BASE/'filter_policy.json',template)
    thresholds=[]
    for level in levels:
        for endpoint in template['selected_endpoints']:
            high=endpoint['preferred_direction']=='높음 선호'
            thresholds.append(dict(level=level['name'],endpoint=endpoint['endpoint'],direction=endpoint['preferred_direction'],
                operator='>=' if high else '<=',drugbank_percentile_threshold=100-level['adverse_percentile_upper_bound'] if high else level['adverse_percentile_upper_bound']))
    pd.DataFrame(thresholds).to_csv(BASE/'endpoint_thresholds.tsv',sep='\t',index=False,encoding='utf-8-sig')
    print('FILTER_POLICY',json.dumps(levels))

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--set-coverage',type=float,nargs=3)
    parser.add_argument('--configure-only',action='store_true')
    args=parser.parse_args()
    if args.set_coverage is not None:configure(args.set_coverage)
    if args.configure_only:return
    state=read(BASE/'checkpoint.json')
    assert state.get('complete') and state['completed_rows']==EXPECTED_ROWS,'Full predictions not yet complete'
    policy=read(BASE/'filter_policy.json')
    assert policy['status']=='configured_from_user_choice'
    source=BASE/'admet_ai_ro5_all.parquet'
    assert sha(source)==state['merged_sha256']
    organic=pl.read_parquet(BASE.parent/'activity_model/candidate_analysis/organic_candidates_with_regression.parquet',columns=['chembl_id']).get_column('chembl_id').to_list()
    assert len(organic)==14322
    lf=pl.scan_parquet(source)
    adverse=[]
    for endpoint in policy['selected_endpoints']:
        col=pl.col(endpoint['endpoint']+'_drugbank_approved_percentile')
        adverse.append(col if endpoint['preferred_direction']=='낮음 선호' else 100-col)
    lf=lf.with_columns(pl.when(pl.col('admet_status')=='ok').then(pl.max_horizontal(adverse)).otherwise(None).alias('worst_directional_percentile'),
        (pl.col('jh2_mixed_classifier_score')>=.1).alias('activity_pass'),
        pl.col('chembl_id').is_in(organic).alias('in_organic_activity_candidates'))
    flags=[]
    for level in policy['strictness_levels']:
        name='admet_pass_'+level['name'];flags.append(name)
        lf=lf.with_columns((pl.col('worst_directional_percentile')<=level['adverse_percentile_upper_bound']+1e-10).alias(name))
    decisions=lf.select(['source_row_number','chembl_id','admet_batch','admet_microbatch','admet_status','admet_error',
        'jh2_mixed_classifier_score','activity_pass','in_organic_activity_candidates','worst_directional_percentile']+flags)
    decisions.sink_parquet(BASE/'decision_matrix.parquet',compression='zstd')
    df=pl.read_parquet(BASE/'decision_matrix.parquet')
    assert df.height==EXPECTED_ROWS and df.get_column('chembl_id').n_unique()==EXPECTED_ROWS
    assert df.get_column('activity_pass').sum()==14466
    df.filter(pl.col('admet_status')!='ok').write_parquet(BASE/'failed_molecules.parquet',compression='zstd')
    # Counts are evaluated through both orders, not merely assumed equal.
    comparisons=[];stage_rows=[];intersections=[]
    activity_audit=read(BASE.parent/'activity_model/full_ro5_screen/completion_audit.json')
    activity_seconds=activity_audit['sum_processing_batch_seconds']
    completion=read(BASE/'completion_audit.json');init=read(BASE/'runtime.json')['model_initialization_seconds']
    admet_seconds=completion['processing_seconds']+init
    activity_subset_seconds=0.
    grouped=df.group_by(['admet_batch','admet_microbatch']).agg(pl.len().alias('rows'),pl.col('in_organic_activity_candidates').sum().alias('organic_active_rows'))
    allocations={(r['admet_batch'],r['admet_microbatch']):r for r in grouped.to_dicts()}
    for batch in state['batches']:
        chunkdir=BASE/'inflight'/f"part-{batch['batch']:06d}"
        for path in sorted(chunkdir.glob('chunk-*.json')):
            micro=read(path);part=allocations[(micro['batch'],micro['microbatch'])]
            activity_subset_seconds+=micro['total_seconds']*part['organic_active_rows']/part['rows']
        count=df.filter((pl.col('admet_batch')==batch['batch'])&pl.col('in_organic_activity_candidates')).height
        activity_subset_seconds+=batch.get('batch_assembly_seconds',0)*count/batch['rows']
    activity_subset_seconds+=init
    for level in policy['strictness_levels']:
        name=level['name'];flag='admet_pass_'+name
        D=df.filter(pl.col(flag).fill_null(False))
        A=df.filter(pl.col('activity_pass'))
        left=A.filter(pl.col(flag).fill_null(False))
        right=D.filter(pl.col('activity_pass'))
        left_ids=set(left['chembl_id'].to_list());right_ids=set(right['chembl_id'].to_list())
        assert left_ids==right_ids
        final_left=left.filter(pl.col('in_organic_activity_candidates'))
        final_right=right.filter(pl.col('in_organic_activity_candidates'))
        left_final=set(final_left['chembl_id'].to_list());right_final=set(final_right['chembl_id'].to_list())
        assert left_final==right_final
        final_left.write_parquet(BASE/f'final_candidates_{name}.parquet',compression='zstd')
        activity_after_est=activity_seconds*D.height/EXPECTED_ROWS
        comparisons.append(dict(level=name,Ro5_rows=EXPECTED_ROWS,activity_first_pass=14466,organic_activity_first_pass=14322,
            ADMET_first_pass=D.height,activity_ADMET_intersection=len(left_ids),final_organic_candidates=len(left_final),
            final_overlap=len(left_final),Jaccard=1.0 if left_final else None,
            activity_first_total_estimated_seconds=activity_seconds+activity_subset_seconds,
            ADMET_first_total_estimated_seconds=admet_seconds+activity_after_est,
            activity_first_ADMET_estimated_seconds=activity_subset_seconds,
            full_ADMET_observed_seconds=admet_seconds,full_activity_previous_observed_seconds=activity_seconds,
            ADMET_first_activity_estimated_seconds=activity_after_est,
            unknown_ADMET_rows=int(df['admet_status'].ne('ok').sum()),
            unknown_ADMET_among_active=A.filter(pl.col('admet_status')!='ok').height,
            reference_target_retention=level['target_reference_retention'],reference_actual_retained=level['actual_reference_retained']))
        for path,steps in [('activity_then_ADMET',[
            ('activity',EXPECTED_ROWS,14466,activity_seconds,'previous_full_activity_pipeline_measured'),
            ('organic',14466,14322,None,'not_timed'),
            ('ADMET',14322,len(left_final),activity_subset_seconds,'estimated_proportional_microbatch_cost')]),
            ('ADMET_then_activity',[
            ('ADMET',EXPECTED_ROWS,D.height,admet_seconds,'measured_full_ADMET'),
            ('activity',D.height,len(left_ids),activity_after_est,'estimated_proportional_previous_full_activity_cost'),
            ('organic',len(left_ids),len(left_final),None,'not_timed')])]:
            for i,(stage,inp,out,seconds,basis) in enumerate(steps,1):
                stage_rows.append(dict(level=name,path=path,stage_order=i,stage=stage,input_rows=inp,output_rows=out,seconds=seconds,timing_basis=basis))
    pd.DataFrame(comparisons).to_csv(BASE/'funnel_comparison.tsv',sep='\t',index=False,encoding='utf-8-sig')
    pd.DataFrame(stage_rows).to_csv(BASE/'funnel_stage_counts_and_times.tsv',sep='\t',index=False,encoding='utf-8-sig')
    write(BASE/'funnel_comparison.json',dict(results=comparisons,
        timing_limitations=['ADMET-first full ADMET is observed; subset-only ADMET is estimated by proportional microbatch time, not separately executed.',
            'Activity reference time is the earlier complete activity+WT+similarity pipeline (779.57 s), not isolated primary MLP inference.',
            'Activity after ADMET is estimated proportionally; future hardware contention and molecular complexity can change runtime.',
            'Organic filtering time is not measured and omitted from totals; final merge and report generation excluded.',
            'Same fixed filters commute. Different stage counts and compute costs do not imply different final candidate quality.'],
        source_input_rows=EXPECTED_ROWS,threshold_policy_sha256=sha(BASE/'filter_policy.json'),completed_utc=utc()))
    print('FUNNELS',json.dumps(comparisons,ensure_ascii=False))

if __name__=='__main__':main()
