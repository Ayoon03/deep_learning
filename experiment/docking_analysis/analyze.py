"""Post-docking exploratory analysis; no new docking or final candidate selection."""
from pathlib import Path
import datetime,hashlib,json,importlib.metadata as metadata,itertools
import numpy as np,pandas as pd
from scipy.stats import spearmanr,pearsonr,mannwhitneyu

BASE=Path(__file__).resolve().parent
EXP=BASE.parent
DOCK=EXP/'docking_full'
CUTOFFS=[.5,.7,.8,.8034]
QUANTILES=[0,.01,.05,.10,.25,.50,.75,.90,.95,.99,1]
BASE.mkdir(exist_ok=True)
(BASE/'figures').mkdir(exist_ok=True)
(BASE/'top200').mkdir(exist_ok=True)

def utc():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def tag(c):return str(c).replace('.','p')
def sha(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as f:
        for b in iter(lambda:f.read(4*1024*1024),b''):h.update(b)
    return h.hexdigest()
def read(path):return json.loads(Path(path).read_text(encoding='utf-8-sig'))
def write(name,value):
    (BASE/name).write_text(json.dumps(value,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')
def save(frame,name):
    frame.to_csv(BASE/(name+'.csv'),index=False,encoding='utf-8-sig')
    frame.to_parquet(BASE/(name+'.parquet'),index=False,compression='zstd')

def choose_pose(poses,cutoff=None):
    eligible=poses if cutoff is None else poses[poses.CNNscore>=cutoff]
    # Confidence is eligibility only. Neither CNNscore nor CNNaffinity breaks molecule-rank ties.
    return eligible.sort_values(['dock_id','affinity','rank'],kind='stable').drop_duplicates('dock_id')

def correlation(frame,label):
    return dict(selection=label,n=len(frame),spearman_affinity_CNNaffinity=float(spearmanr(frame.affinity,frame.CNNaffinity).statistic),
        spearman_negative_affinity_CNNaffinity=float(spearmanr(-frame.affinity,frame.CNNaffinity).statistic),
        pearson_affinity_CNNaffinity=float(pearsonr(frame.affinity,frame.CNNaffinity).statistic))

def cohort(frame):
    return {'primary':frame[frame.in_primary],
        'similarity_only':frame[frame.in_similarity_control & ~frame.in_primary]}

def describe(values):
    x=np.asarray(values,dtype=float)
    return dict(n=len(x),mean=float(x.mean()),sd=float(x.std(ddof=1)),min=float(x.min()),
        p05=float(np.quantile(x,.05)),q25=float(np.quantile(x,.25)),median=float(np.median(x)),
        q75=float(np.quantile(x,.75)),p95=float(np.quantile(x,.95)),max=float(x.max()))

def pair_superiority(a,b,higher):
    # P(primary preferred to control) + half the ties; descriptive, not a hypothesis test.
    if not higher:a,b=-np.asarray(a),-np.asarray(b)
    return float(mannwhitneyu(a,b,alternative='two-sided',method='asymptotic').statistic/(len(a)*len(b)))

def compare(frame,label):
    groups=cohort(frame);stats=[];effects=[];strata=[]
    for group,sub in groups.items():
        for score in ['affinity','CNNaffinity','CNNscore','molecular_weight','heavy_atoms','rotatable_bonds']:
            stats.append(dict(selection=label,group=group,score=score,**describe(sub[score])))
    a,b=groups['primary'],groups['similarity_only']
    # Coarse standardization for size/flexibility, using the same fixed bins for every cutoff.
    work=frame.copy()
    work['MW_bin']=pd.cut(work.molecular_weight,[0,250,300,350,400,450,500,np.inf],right=False).astype(str)
    work['rotatable_bin']=pd.cut(work.rotatable_bonds,[-.5,3.5,6.5,10.5,np.inf],right=False).astype(str)
    for score,higher in [('affinity',False),('CNNaffinity',True)]:
        prob=pair_superiority(a[score].to_numpy(),b[score].to_numpy(),higher)
        rows=[]
        for (mw,rot),sub in work.groupby(['MW_bin','rotatable_bin'],observed=True):
            sets=cohort(sub);x,y=sets['primary'],sets['similarity_only']
            if len(x)>=5 and len(y)>=5:
                rows.append(dict(selection=label,score=score,MW_bin=mw,rotatable_bin=rot,n_primary=len(x),n_control=len(y),
                    p_primary_better=pair_superiority(x[score].to_numpy(),y[score].to_numpy(),higher)))
        covered_control=sum(r['n_control'] for r in rows)
        adjusted=sum(r['p_primary_better']*r['n_control'] for r in rows)/covered_control if covered_control else None
        effects.append(dict(selection=label,score=score,n_primary=len(a),n_similarity_only=len(b),
            median_primary=float(a[score].median()),median_control=float(b[score].median()),
            median_difference_primary_minus_control=float(a[score].median()-b[score].median()),
            p_primary_better=prob,cliffs_delta_in_preferred_direction=2*prob-1,
            MW_rotatable_stratified_p_primary_better=adjusted,
            stratified_control_coverage_fraction=covered_control/len(b),
            interpretation='Descriptive comparisons of model scores; no experimental binding or causal model benefit established'))
        strata.extend(rows)
    return stats,effects,strata

def main():
    members=pd.read_parquet(DOCK/'input_membership.parquet')
    units=pd.read_parquet(DOCK/'unit_results.parquet')
    poses=pd.read_parquet(DOCK/'all_pose_metrics.parquet')
    assert len(units)==16279 and len(poses)==146484
    assert not poses.duplicated(['dock_id','rank']).any()
    assert (poses.groupby('dock_id').size()==9).all()
    assert np.isfinite(poses[['affinity','CNNscore','CNNaffinity']].to_numpy()).all()
    assert members.chembl_id.is_unique and units.dock_id.is_unique
    control=members[members.in_similarity_control & ~members.in_primary]
    assert len(control)==2145 and control.dock_id.nunique()==2110
    assert not set(control.dock_id)&set(members.loc[members.in_primary,'dock_id'])
    units=units.drop(columns=['affinity','CNNscore','CNNaffinity'])
    aliases=members.groupby('dock_id').chembl_id.agg(lambda x:';'.join(sorted(x))).rename('all_chembl_ids')
    units=units.merge(aliases,on='dock_id',validate='one_to_one')
    units['cohort']=np.select([units.in_primary & units.in_similarity_control,units.in_primary],
        ['both','activity_only'],default='similarity_only')
    success=units[units.status=='success']
    best_cnn=poses.sort_values(['dock_id','CNNscore','rank'],ascending=[True,False,True]).drop_duplicates('dock_id')
    best_aff=choose_pose(poses)
    assert len(best_cnn)==len(best_aff)==len(success)==16276
    cnn=best_cnn.merge(units,on='dock_id',validate='one_to_one')
    aff=best_aff.merge(units,on='dock_id',validate='one_to_one')
    selections={'CNNscore_best_pose':cnn,'affinity_best_unfiltered':aff}
    choice=best_cnn[['dock_id','rank','affinity','CNNscore','CNNaffinity']].merge(
        best_aff[['dock_id','rank','affinity','CNNscore','CNNaffinity']],on='dock_id',suffixes=('_CNNbest','_affinitybest'),validate='one_to_one')
    choice['different_pose']=choice.rank_CNNbest!=choice.rank_affinitybest
    choice['affinity_penalty_CNNbest']=choice.affinity_CNNbest-choice.affinity_affinitybest
    # Tie-aware optimal-set overlap; do not count equivalent maxima/minima as disagreement.
    extrema=poses.groupby('dock_id').agg(min_affinity=('affinity','min'),max_CNNscore=('CNNscore','max'))
    test=poses.merge(extrema,on='dock_id')
    test['affinity_optimal']=np.isclose(test.affinity,test.min_affinity,rtol=0,atol=1e-6)
    test['CNN_optimal']=np.isclose(test.CNNscore,test.max_CNNscore,rtol=0,atol=1e-10)
    overlapping=set(test.loc[test.affinity_optimal & test.CNN_optimal,'dock_id'])
    choice['no_overlap_between_optimal_pose_sets']=~choice.dock_id.isin(overlapping)
    choice=choice.merge(units[['dock_id','chembl_id','cohort','in_primary','in_similarity_control','alias_count']],on='dock_id')
    save(choice,'pose_choice_comparison')
    mismatch=dict(unique_structures=len(choice),different_pose_n=int(choice.different_pose.sum()),
        different_pose_percent=float(100*choice.different_pose.mean()),
        tie_aware_disagreement_n=int(choice.no_overlap_between_optimal_pose_sets.sum()),
        tie_aware_disagreement_percent=float(100*choice.no_overlap_between_optimal_pose_sets.mean()),
        ID_weighted_different_n=int(choice.loc[choice.different_pose,'alias_count'].sum()),
        ID_weighted_successful_n=int(choice.alias_count.sum()),
        affinity_penalty_median=float(choice.affinity_penalty_CNNbest.median()),
        affinity_penalty_p95=float(choice.affinity_penalty_CNNbest.quantile(.95)))
    quantiles=[]
    for label,frame in {'all_unique':cnn,**cohort(cnn)}.items():
        for q in QUANTILES:quantiles.append(dict(population=label,statistic='maximum CNNscore per molecule',n=len(frame),quantile=q,CNNscore=float(frame.CNNscore.quantile(q))))
    for q in QUANTILES:quantiles.append(dict(population='all_poses',statistic='pose-level score; correlated observations',n=len(poses),quantile=q,CNNscore=float(poses.CNNscore.quantile(q))))
    save(pd.DataFrame(quantiles),'CNNscore_quantiles')
    thresholds=sorted(set([0,.1,.2,.3,.4,.5,.6,.7,.75,.8,.8034,.85,.9,.95,.99]))
    ref=pd.read_csv(EXP/'redocking/redocking_results.tsv',sep='\t')
    raw_ref=float(ref.loc[ref.receptor=='8S9A_A_receptor.pdb','CNNscore'].iloc[0])
    cut_counts=[]
    for cutoff in sorted(set(thresholds+[raw_ref])):
        eligible=cnn[cnn.CNNscore>=cutoff]
        primary_ids=int(members[members.in_primary & members.dock_id.isin(eligible.dock_id)].shape[0])
        control_ids=int(control.dock_id.isin(eligible.dock_id).sum())
        cut_counts.append(dict(cutoff=cutoff,remaining_unique_structures=len(eligible),
            percent_of_successful_structures=100*len(eligible)/len(cnn),removed_unique_structures=len(cnn)-len(eligible),
            remaining_original_IDs=int(members.dock_id.isin(eligible.dock_id).sum()),
            remaining_primary_IDs=primary_ids,remaining_similarity_only_IDs=control_ids,
            remaining_primary_unique=int(eligible.in_primary.sum()),
            remaining_similarity_only_unique=int((~eligible.in_primary & eligible.in_similarity_control).sum()),
            remaining_poses=int((poses.CNNscore>=cutoff).sum())))
    save(pd.DataFrame(cut_counts),'CNNscore_cutoff_counts')
    tops={};cohort_stats=[];effects=[];strata=[];correlations=[];top_summary=[]
    for cutoff in CUTOFFS:
        selection=choose_pose(poses,cutoff).merge(units,on='dock_id',validate='one_to_one')
        name='CNNscore_ge_'+str(cutoff);selections[name]=selection
        selection=selection.sort_values(['affinity','chembl_id','dock_id'],kind='stable').copy()
        selection['analysis_rank']=np.arange(1,len(selection)+1)
        selection['CNNscore_cutoff']=cutoff
        save(selection,'selected_poses_'+tag(cutoff))
        top=selection.head(200).copy();assert len(top)==200 and top.dock_id.is_unique
        tops[cutoff]=top;top.to_parquet(BASE/'top200'/('unenriched_'+tag(cutoff)+'.parquet'),index=False)
        top_summary.append(dict(cutoff=cutoff,unique_structures=len(top),original_ID_aliases=int(top.alias_count.sum()),
            **{f'n_{g}':int((top.cohort==g).sum()) for g in ['activity_only','both','similarity_only']},
            affinity_at_rank200=float(top.affinity.iloc[-1]),affinity_best=float(top.affinity.iloc[0])))
    # Baselines and all four quality gates share the same pose-selection rule except the named CNN baseline.
    for name,frame in selections.items():
        correlations.append(correlation(frame,name))
        if name!='CNNscore_best_pose':
            a,b,c=compare(frame,name);cohort_stats.extend(a);effects.extend(b);strata.extend(c)
    save(pd.DataFrame(correlations),'score_correlations')
    save(pd.DataFrame(cohort_stats),'cohort_distribution_statistics')
    save(pd.DataFrame(effects),'cohort_effect_sizes')
    save(pd.DataFrame(strata),'cohort_size_flexibility_strata')
    save(pd.DataFrame(top_summary),'top200_group_counts')
    overlaps=[]
    matrix=pd.DataFrame(index=CUTOFFS,columns=CUTOFFS,dtype=int)
    for a,b in itertools.product(CUTOFFS,CUTOFFS):matrix.loc[a,b]=len(set(tops[a].dock_id)&set(tops[b].dock_id))
    matrix.index.name='cutoff';matrix.to_csv(BASE/'top200_overlap_matrix.csv',encoding='utf-8-sig')
    for a,b in itertools.combinations(CUTOFFS,2):
        aa,bb=tops[a],tops[b];same=aa[['dock_id','analysis_rank','rank']].merge(bb[['dock_id','analysis_rank','rank']],on='dock_id',suffixes=('_a','_b'))
        common=len(same)
        overlaps.append(dict(cutoff_a=a,cutoff_b=b,intersection=common,percent_of_200=common/2,
            jaccard=common/(400-common),only_a=200-common,only_b=200-common,
            same_selected_pose_in_common=int((same['rank_a']==same['rank_b']).sum()),
            different_selected_pose_in_common=int((same['rank_a']!=same['rank_b']).sum()),
            spearman_rank_in_common=float(spearmanr(same.analysis_rank_a,same.analysis_rank_b).statistic)))
    save(pd.DataFrame(overlaps),'top200_overlap_pairs')
    intersection=set.intersection(*(set(t.dock_id) for t in tops.values()))
    union=set.union(*(set(t.dock_id) for t in tops.values()))
    stable=units[units.dock_id.isin(union)].copy()
    for cutoff,top in tops.items():
        stable['rank_'+tag(cutoff)]=stable.dock_id.map(top.set_index('dock_id').analysis_rank)
    stable['in_all_four_top200']=stable.dock_id.isin(intersection);save(stable,'top200_union_membership')
    rounding_difference=cnn[(cnn.CNNscore>=raw_ref)&(cnn.CNNscore<.8034)]
    save(rounding_difference,'redocking_reference_rounding_boundary')
    audit=dict(created_utc=utc(),analysis_only=True,final_candidates_selected=False,new_docking_performed=False,
        user_cutoffs=CUTOFFS,selection_rule='For each molecule, filter poses by CNNscore >= cutoff, then choose minimum-affinity pose. Rank molecules by affinity ascending; exact ties by ChEMBL ID. All three scores come from that same selected pose.',
        confidence_score_not_used_for_inter_molecule_ranking=True,
        counts=dict(primary_IDs=14322,similarity_only_IDs=2145,primary_unique=14169,similarity_only_unique=2110,
            primary_successful_unique=14166,similarity_only_successful_unique=2110,shared_primary_control_structures=0),
        pose_choice=mismatch,reference=dict(receptor='8S9A_A_receptor.pdb',raw_CNNscore=raw_ref,requested_rounded_cutoff=.8034,
            raw_reference_passes_rounded_cutoff=raw_ref>=.8034,library_structures_in_rounding_gap=len(rounding_difference),
            warning='Single correct redocking pose is a contextual reference, not a calibrated universal threshold; 0.8034 is the rounded display value.'),
        all_four_top200_intersection=len(intersection),all_four_top200_union=len(union),
        input_sha256={str(p.relative_to(EXP)):sha(p) for p in [DOCK/'input_membership.parquet',DOCK/'unit_results.parquet',DOCK/'all_pose_metrics.parquet',EXP/'redocking/redocking_results.tsv']},
        versions={p:metadata.version(p) for p in ['numpy','pandas','scipy','matplotlib','rdkit']})
    write('analysis_summary.json',audit)
    print('ANALYSIS',json.dumps(audit),flush=True)
    print('FOUR_CUTOFF_COUNTS',pd.DataFrame(cut_counts).query('cutoff in @CUTOFFS').to_json(orient='records'),flush=True)
    print('CORRELATIONS',pd.DataFrame(correlations).to_json(orient='records'),flush=True)
    print('OVERLAPS',pd.DataFrame(overlaps).to_json(orient='records'),flush=True)

if __name__=='__main__':main()
