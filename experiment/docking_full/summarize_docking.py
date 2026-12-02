"""Audited molecule-level top-1 distributions; all poses remain available separately."""
from common import *
import argparse,collections,math
import numpy as np,pandas as pd
from scipy.stats import spearmanr
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

def statistics(frame):
    answer={};rows=[];hist=[]
    groups={'all_unique':frame,'primary':frame[frame.in_primary],
        'similarity_control':frame[frame.in_similarity_control]}
    for name,sub in groups.items():
        ok=sub[sub.status=='success'];entry=dict(input_structures=len(sub),successful_structures=len(ok),
            failed_structures=int((sub.status=='failed').sum()),scores={},spearman={})
        for column in ['affinity','CNNscore','CNNaffinity']:
            x=pd.to_numeric(ok[column],errors='coerce').dropna().to_numpy(dtype=float)
            assert np.isfinite(x).all()
            if len(x):
                values=dict(n=len(x),min=float(x.min()),p01=float(np.quantile(x,.01)),p05=float(np.quantile(x,.05)),
                    p25=float(np.quantile(x,.25)),median=float(np.median(x)),p75=float(np.quantile(x,.75)),
                    p95=float(np.quantile(x,.95)),p99=float(np.quantile(x,.99)),max=float(x.max()),mean=float(x.mean()),
                    std=float(x.std(ddof=1)) if len(x)>1 else None)
                counts,edges=np.histogram(x,bins=50)
                for i,count in enumerate(counts):hist.append(dict(group=name,score=column,left=edges[i],right=edges[i+1],count=int(count)))
            else:values=dict(n=0,reason='No finite scored observations; CNN disabled or no successful structures')
            entry['scores'][column]=values;rows.append(dict(group=name,score=column,**values))
        pair=ok[['affinity','CNNscore']].dropna()
        r=float(spearmanr(pair.affinity,pair.CNNscore).statistic) if len(pair)>1 and pair.nunique().min()>1 else None
        entry['spearman']=dict(n=len(pair),affinity_vs_CNNscore=r,negative_affinity_vs_CNNscore=-r if r is not None else None)
        entry['poses_per_successful_structure']={str(int(k)):int(v) for k,v in ok.num_poses.value_counts().sort_index().items()}
        answer[name]=entry
    return answer,pd.DataFrame(rows),pd.DataFrame(hist)

def plot(frame,summary,out,title):
    out.mkdir(parents=True,exist_ok=True);ok=frame[frame.status=='success']
    fig,axes=plt.subplots(1,3,figsize=(15,4.6),layout='constrained')
    for ax,column,color,label in zip(axes[:2],['affinity','CNNscore'],['#0072B2','#D55E00'],
            ['Affinity (kcal/mol; lower preferred)','CNNscore (higher preferred)']):
        values=ok[column].dropna().astype(float)
        if len(values):ax.hist(values,bins=50,color=color,edgecolor='white',linewidth=.3)
        else:ax.text(.5,.5,'Not computed',ha='center',transform=ax.transAxes)
        ax.set(xlabel=label,ylabel='Unique structures',title=f'Top-1: {column}')
    pair=ok[['affinity','CNNscore']].dropna()
    if len(pair):
        grid=axes[2].hexbin(pair.affinity,pair.CNNscore,gridsize=45,mincnt=1,bins='log',cmap='viridis')
        fig.colorbar(grid,ax=axes[2],label='Structure count (log scale)')
    else:axes[2].text(.5,.5,'CNN not computed',ha='center',transform=axes[2].transAxes)
    rho=summary['all_unique']['spearman']['affinity_vs_CNNscore']
    axes[2].set(xlabel='Affinity (kcal/mol)',ylabel='CNNscore',title=f"Spearman rho = {rho:.3f}" if rho is not None else 'Spearman unavailable')
    fig.suptitle(f'{title}\nOne GNINA-ranked top pose per unique structure; successful n={len(ok):,}',fontsize=12)
    fig.savefig(out/'score_distributions.png',dpi=250);fig.savefig(out/'score_distributions.pdf');plt.close(fig)

def main():
    parser=argparse.ArgumentParser();parser.add_argument('--benchmark-preview',choices=[r['name'] for r in MODES]);args=parser.parse_args()
    if args.benchmark_preview:
        sample=pd.read_parquet(BASE/'benchmark/sample_100.parquet')
        poses=pd.read_parquet(BASE/'benchmark'/args.benchmark_preview/'pose_metrics.parquet')
        top=poses[poses['rank']==1].drop(columns=['pose_file','sdf_record_index'])
        frame=sample.merge(top,on='dock_id',validate='one_to_one',how='left');frame['status']=np.where(frame.affinity.notna(),'success','failed')
        frame['num_poses']=frame.dock_id.map(poses.dock_id.value_counts()).fillna(0).astype(int)
        target=BASE/'benchmark'/args.benchmark_preview/'preview';target.mkdir(exist_ok=True)
        summary,tab,hist=statistics(frame);write(target/'summary.json',dict(benchmark_only=True,groups=summary))
        tab.to_csv(target/'score_distribution_summary.tsv',sep='\t',index=False);hist.to_csv(target/'histogram_data.tsv',sep='\t',index=False)
        plot(frame,summary,target,'Benchmark preview ONLY: '+args.benchmark_preview)
        print('BENCHMARK_PREVIEW',len(frame));return
    audit=read(BASE/'completion_audit.json');assert audit['complete']
    frame=pd.read_parquet(BASE/'unit_results.parquet');records=pd.read_parquet(BASE/'record_results.parquet')
    membership=pd.read_parquet(BASE/'input_membership.parquet');poses=pd.read_parquet(BASE/'all_pose_metrics.parquet')
    assert records.chembl_id.is_unique and set(records.chembl_id)==set(membership.chembl_id)
    assert frame.dock_id.is_unique and len(frame)==audit['unique_input_structures']
    assert set(records.status)<= {'success','failed'} and records.status.notna().all()
    counts=poses.dock_id.value_counts();ok=frame[frame.status=='success']
    assert set(counts.index)==set(ok.dock_id)
    assert (ok.num_poses.to_numpy()==ok.dock_id.map(counts).to_numpy()).all()
    assert poses['rank'].between(1,9).all() and not poses.duplicated(['dock_id','rank']).any()
    observed=collections.Counter(block.lstrip('\r\n').splitlines()[0] for block in sdf_records(BASE/'all_poses.sdf'))
    assert dict(observed)==counts.to_dict(),'Merged SDF disagrees with pose table'
    top=poses[poses['rank']==1].set_index('dock_id')
    for column in ['affinity','CNNscore','CNNaffinity']:
        assert np.allclose(pd.to_numeric(ok[column]).to_numpy(dtype=float),pd.to_numeric(top.loc[ok.dock_id,column]).to_numpy(dtype=float),equal_nan=True)
    summary,tab,hist=statistics(frame)
    value=dict(complete=True,statistical_unit='One top-1 pose per unique prepared structure; aliases and other poses not treated as independent',
        top1_order='CNNscore' if audit['mode']['cnn']!='none' else 'Energy',groups=summary,
        groups_overlap=True,cohort_comparison_note='Shared structures are included in each named cohort; cohorts are not independent samples',
        score_directions=dict(affinity='lower is preferred; kcal/mol',CNNscore='higher is preferred',CNNaffinity='higher is preferred; predicted pK'),
        final_ID_set_verified=True,merged_SDF_and_pose_table_verified=True,updated_utc=utc())
    write(BASE/'summary.json',value);tab.to_csv(BASE/'score_distribution_summary.tsv',sep='\t',index=False,encoding='utf-8-sig')
    hist.to_csv(BASE/'histogram_data.tsv',sep='\t',index=False,encoding='utf-8-sig')
    plot(frame,summary,BASE/'figures','TYK2 JH2 docking: '+audit['mode']['name'])
    write(BASE/'summary_validation.json',dict(complete=True,input_IDs=len(records),unique_structures=len(frame),poses=len(poses),
        outputs_sha256={str(p.relative_to(BASE)):sha(p) for p in [BASE/'summary.json',BASE/'figures/score_distributions.png',BASE/'figures/score_distributions.pdf']},updated_utc=utc()))
    from write_report import main as report
    report();print('SUMMARY_COMPLETE',json.dumps(value),flush=True)

if __name__=='__main__':main()
