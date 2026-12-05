"""Size/LE/PAINS review and fixed-policy shortlist proposals; originals unchanged."""
from pathlib import Path
import csv,datetime,hashlib,json,re
import numpy as np,pandas as pd,polars as pl
from scipy.stats import spearmanr,linregress
from rdkit import Chem,RDConfig,rdBase
from rdkit.Chem import FilterCatalog,Draw,rdDepictor
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

BASE=Path(__file__).resolve().parent
CAND=BASE.parent
EXP=CAND.parent
DOCK=EXP/'docking_full'
ADMET=EXP/'admet_ai_full'
LEVELS=['loose','normal','strict']

def sha(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as f:
        for chunk in iter(lambda:f.read(8*1024*1024),b''):h.update(chunk)
    return h.hexdigest()

def save(df,name):
    df.to_csv(BASE/(name+'.csv'),index=False,encoding='utf-8-sig')
    df.to_parquet(BASE/(name+'.parquet'),index=False,compression='zstd')

def write(name,data):
    (BASE/name).write_text(json.dumps(data,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')

def group_masks(df):
    return {'all':np.ones(len(df),dtype=bool),'primary':df.in_primary.to_numpy(),
            'similarity_only':(~df.in_primary & df.in_similarity_control).to_numpy(),
            'both':(df.in_primary & df.in_similarity_control).to_numpy(),
            'activity_only':(df.in_primary & ~df.in_similarity_control).to_numpy()}

def stats(frame,name):
    rows=[]
    for label,mask in group_masks(frame).items():
        d=frame.loc[mask];fit=linregress(d.heavy_atoms,d.affinity)
        rows.append(dict(pose_selection=name,group=label,n=len(d),heavy_atoms_min=int(d.heavy_atoms.min()),
            heavy_atoms_max=int(d.heavy_atoms.max()),spearman_affinity_HAC=float(spearmanr(d.heavy_atoms,d.affinity).statistic),
            pearson_affinity_HAC=float(fit.rvalue),OLS_slope_kcal_mol_per_heavy_atom=float(fit.slope),
            OLS_intercept=float(fit.intercept),OLS_R_squared=float(fit.rvalue**2),
            interpretation='Descriptive association in a preselected library, not a causal decomposition of true binding energy'))
    return rows

def main():
    BASE.mkdir(exist_ok=True);(BASE/'figures').mkdir(exist_ok=True)
    input_paths=[CAND/'all_20_candidates.parquet',DOCK/'all_pose_metrics.parquet',DOCK/'unit_results.parquet',
        ADMET/'filter_policy.json',ADMET/'endpoint_thresholds.tsv',ADMET/'decision_matrix.parquet',
        ADMET/'reference/approved_reference_percentiles.parquet',EXP.parent/'predict.py']
    hashes={str(p.relative_to(EXP.parent)):sha(p) for p in input_paths}
    d=pd.read_parquet(input_paths[0]);assert len(d)==20 and d.dock_id.is_unique
    d=d.rename(columns={'selected_by_user_rule':'original_A_B_selection_by_user_rule'})
    d['proposal_only_not_confirmed']=True
    d['review_status']='awaiting_user_confirmation'
    d['heavy_atoms_recomputed']=[Chem.MolFromSmiles(s).GetNumHeavyAtoms() for s in d.model_smiles]
    assert (d.heavy_atoms==d.heavy_atoms_recomputed).all()
    d['ligand_efficiency_docking']=-d.affinity/d.heavy_atoms_recomputed
    d['LE_rank_20']=d.ligand_efficiency_docking.rank(ascending=False,method='min').astype(int)
    d['affinity_rank_20']=d.affinity.rank(ascending=True,method='min').astype(int)
    d['LE_rank_within_track']=d.groupby('selection_track').ligand_efficiency_docking.rank(ascending=False,method='min').astype(int)
    d['rank_gain_after_LE']=d.affinity_rank_20-d.LE_rank_20
    d['pass_logS_ge_neg4']=d.pred_logS_professor_log10_mol_L>=-4
    d['pass_LE_ge_0p30']=d.ligand_efficiency_docking>=.30
    params=FilterCatalog.FilterCatalogParams();params.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.PAINS)
    catalog=FilterCatalog.FilterCatalog(params);assert catalog.GetNumEntries()==480
    smarts_path=Path(RDConfig.RDDataDir)/'Pains/wehi_pains.csv'
    smarts={}
    with smarts_path.open(newline='',encoding='utf-8') as f:
        for pattern,description in csv.reader(f):smarts[description.removeprefix('<regId=').removesuffix('>')]=pattern
    patterns=[];counts=[];pattern_names=[];highlight_mols=[];highlight_atoms=[];highlight_legends=[]
    for row in d.itertuples():
        mol=Chem.MolFromSmiles(row.model_smiles);entries=catalog.GetMatches(mol)
        counts.append(len(entries));pattern_names.append(';'.join(e.GetDescription() for e in entries))
        assert len(entries)==int(row.PAINS_alert)
        for entry in entries:
            name=entry.GetDescription();matches=entry.GetFilterMatches(mol)
            atoms=sorted({int(tuple(p)[1]) for match in matches for p in match.atomPairs})
            patterns.append(dict(candidate_label=row.candidate_label,chembl_id=row.chembl_id,pattern_name=name,
                filter_set=entry.GetProp('FilterSet'),scope=entry.GetProp('Scope'),SMARTS=smarts[name],
                matched_atom_indices_0based=json.dumps(atoms),reference=entry.GetProp('Reference')))
            depict=Chem.Mol(mol);rdDepictor.Compute2DCoords(depict)
            highlight_mols.append(depict);highlight_atoms.append(atoms)
            highlight_legends.append(f'{row.candidate_label} | {row.chembl_id}\n{name}')
    d['PAINS_pattern_count']=counts;d['PAINS_patterns']=pattern_names;d['pass_PAINS']=d.PAINS_pattern_count==0
    save(pd.DataFrame(patterns),'pains_matches')
    for svg in [False,True]:
        opts=Draw.MolDrawOptions();opts.legendFontSize=21;opts.legendFraction=.14
        picture=Draw.MolsToGridImage(highlight_mols,molsPerRow=2,subImgSize=(650,480),
            legends=highlight_legends,highlightAtomLists=highlight_atoms,drawOptions=opts,useSVG=svg)
        if svg:(BASE/'figures/pains_matched_patterns.svg').write_text(picture,encoding='utf-8')
        else:picture.save(BASE/'figures/pains_matched_patterns.png')
    policy=json.loads((ADMET/'filter_policy.json').read_text(encoding='utf-8'))
    assert policy['reference_rows']==2579 and len(policy['selected_endpoints'])==30
    endpoint_names=[x['endpoint'] for x in policy['selected_endpoints']]
    pct_cols=[x+'_drugbank_approved_percentile' for x in endpoint_names]
    full_source=ADMET/'admet_ai_ro5_all.parquet'
    cached=BASE/'admet_20_full_policy_values.parquet'
    if cached.exists():admet=pd.read_parquet(cached)
    else:
        admet=pl.scan_parquet(full_source).filter(pl.col('chembl_id').is_in(d.chembl_id.tolist())).select(
            ['chembl_id','model_smiles','admet_status']+endpoint_names+pct_cols).collect(engine='streaming').to_pandas()
        save(admet,'admet_20_full_policy_values')
    assert len(admet)==20 and admet.chembl_id.is_unique and (admet.admet_status=='ok').all()
    admet=admet.set_index('chembl_id').loc[d.chembl_id].reset_index()
    assert (d.model_smiles.to_numpy()==admet.model_smiles.to_numpy()).all()
    assert np.isfinite(admet[pct_cols].to_numpy()).all()
    existing_flags=pl.scan_parquet(ADMET/'decision_matrix.parquet').filter(pl.col('chembl_id').is_in(d.chembl_id.tolist())).collect().to_pandas().set_index('chembl_id').loc[d.chembl_id]
    ref=pd.read_parquet(ADMET/'reference/approved_reference_percentiles.parquet')
    assert len(ref)==2579
    adverse=np.column_stack([admet[e['endpoint']+'_drugbank_approved_percentile'].to_numpy() if e['preferred_direction']=='낮음 선호'
        else 100-admet[e['endpoint']+'_drugbank_approved_percentile'].to_numpy() for e in policy['selected_endpoints']])
    worst=adverse.max(axis=1);d['worst_directional_percentile_30']=worst
    assert np.allclose(worst,existing_flags.worst_directional_percentile.to_numpy(),atol=1e-10,rtol=0)
    assessment=[];level_summary=[]
    for level in policy['strictness_levels']:
        name=level['name'];threshold=level['adverse_percentile_upper_bound']
        assert np.isclose(threshold,np.quantile(ref.worst_directional_percentile,level['target_reference_retention'],method='higher'),atol=1e-10,rtol=0)
        assert int((ref.worst_directional_percentile<=threshold+1e-10).sum())==level['actual_reference_retained']
        flag=worst<=threshold+1e-10;d['pass_ADMET_'+name]=flag
        assert np.array_equal(flag,existing_flags['admet_pass_'+name].to_numpy())
        failures=[]
        for i,r in enumerate(d.itertuples()):
            fail=[]
            for j,e in enumerate(policy['selected_endpoints']):
                endpoint=e['endpoint'];high=e['preferred_direction']=='높음 선호'
                passed=adverse[i,j]<=threshold+1e-10
                if not passed:fail.append(endpoint)
                assessment.append(dict(candidate_label=r.candidate_label,chembl_id=r.chembl_id,level=name,
                    endpoint=endpoint,direction=e['preferred_direction'],operator='>=' if high else '<=',
                    threshold_percentile=100-threshold if high else threshold,
                    raw_prediction=float(admet.loc[i,endpoint]),
                    drugbank_percentile=float(admet.loc[i,endpoint+'_drugbank_approved_percentile']),
                    adverse_percentile=float(adverse[i,j]),passed=bool(passed)))
            failures.append(';'.join(fail))
        d['failed_ADMET_endpoints_'+name]=failures
        d['proposed_all_criteria_'+name]=d.pass_logS_ge_neg4 & d.pass_PAINS & d.pass_LE_ge_0p30 & flag
        subset=d[d['proposed_all_criteria_'+name]].sort_values('ligand_efficiency_docking',ascending=False)
        level_summary.append(dict(level=name,reference_target=level['target_reference_retention'],
            reference_retained=level['actual_reference_retained'],reference_total=2579,
            low_preferred_max_percentile=threshold,high_preferred_min_percentile=100-threshold,
            ADMET_alone_pass=int(flag.sum()),ADMET_alone_fail=int((~flag).sum()),
            combined_n=len(subset),combined_labels=';'.join(subset.candidate_label),combined_IDs=';'.join(subset.chembl_id)))
    for name in LEVELS:
        save(d[d['proposed_all_criteria_'+name]].sort_values('ligand_efficiency_docking',ascending=False),'proposed_'+name)
    save(pd.DataFrame(assessment),'ADMET_endpoint_decisions_30x20x3')
    save(pd.DataFrame(assessment).query('not passed'),'ADMET_failed_endpoints')
    save(pd.DataFrame(level_summary),'ADMET_level_summary')
    (BASE/'ADMET_endpoint_thresholds.tsv').write_bytes((ADMET/'endpoint_thresholds.tsv').read_bytes())
    (BASE/'ADMET_filter_policy_snapshot.json').write_bytes((ADMET/'filter_policy.json').read_bytes())
    independent=[];funnel=[]
    criteria=[('logS >= -4','pass_logS_ge_neg4'),('PAINS negative','pass_PAINS'),('LE >= 0.30','pass_LE_ge_0p30')]+[(f'ADMET {x}','pass_ADMET_'+x) for x in LEVELS]
    for label,col in criteria:
        independent.append(dict(criterion=label,start_n=20,retained_n=int(d[col].sum()),excluded_n=int((~d[col]).sum()),
            retained_A=int(d.loc[d.selection_track=='A',col].sum()),retained_B=int(d.loc[d.selection_track=='B',col].sum()),
            excluded_labels=';'.join(d.loc[~d[col],'candidate_label']),excluded_IDs=';'.join(d.loc[~d[col],'chembl_id'])))
    for level in LEVELS:
        remaining=pd.Series(True,index=d.index)
        for stage,col in [('logS >= -4','pass_logS_ge_neg4'),('ADMET '+level,'pass_ADMET_'+level),('PAINS negative','pass_PAINS'),('LE >= 0.30','pass_LE_ge_0p30')]:
            start=int(remaining.sum());excluded=remaining & ~d[col];remaining &= d[col]
            funnel.append(dict(level=level,stage=stage,input_n=start,newly_excluded_n=int(excluded.sum()),remaining_n=int(remaining.sum()),
                remaining_A=int((remaining & (d.selection_track=='A')).sum()),remaining_B=int((remaining & (d.selection_track=='B')).sum()),
                excluded_labels=';'.join(d.loc[excluded,'candidate_label']),remaining_labels=';'.join(d.loc[remaining,'candidate_label'])))
    save(pd.DataFrame(independent),'independent_filter_counts');save(pd.DataFrame(funnel),'sequential_filter_counts')
    # Full population and exactly the same confidence gate as the twenty candidates.
    units=pd.read_parquet(DOCK/'unit_results.parquet');units=units[units.status=='success'].copy()
    units['heavy_atoms_recomputed']=[Chem.MolFromSmiles(s).GetNumHeavyAtoms() for s in units.model_smiles]
    assert len(units)==16276 and (units.heavy_atoms==units.heavy_atoms_recomputed).all()
    poses=pd.read_parquet(DOCK/'all_pose_metrics.parquet')
    cols=['dock_id','chembl_id','heavy_atoms','model_smiles','in_primary','in_similarity_control']
    selections={
        'best_affinity_all_9':poses.sort_values(['dock_id','affinity','rank']).drop_duplicates('dock_id'),
        'CNNscore_best_pose':poses.sort_values(['dock_id','CNNscore','rank'],ascending=[True,False,True]).drop_duplicates('dock_id'),
        'CNNscore_ge_0p80_best_affinity':poses[poses.CNNscore>=.8].sort_values(['dock_id','affinity','rank']).drop_duplicates('dock_id')}
    correlations=[];same_size=[];hacs=[]
    for label,p in selections.items():
        frame=p.merge(units[cols],on='dock_id',validate='one_to_one')
        frame['ligand_efficiency_docking']=-frame.affinity/frame.heavy_atoms
        selections[label]=frame;save(frame,'population_'+label)
        correlations.extend(stats(frame,label))
        fit=linregress(frame.heavy_atoms,frame.affinity)
        for r in d.itertuples():
            own=frame[frame.dock_id==r.dock_id].iloc[0];same=frame[frame.heavy_atoms==r.heavy_atoms]
            rank=int((same.affinity<own.affinity).sum()+1)
            same_size.append(dict(pose_selection=label,candidate_label=r.candidate_label,chembl_id=r.chembl_id,
                heavy_atoms=int(r.heavy_atoms),affinity_in_this_pose_rule=float(own.affinity),
                selected_20_affinity=float(r.affinity),same_HAC_population_n=len(same),rank_among_same_HAC=rank,
                rank_fraction_percent=100*rank/len(same),same_HAC_median_affinity=float(same.affinity.median()),
                advantage_vs_same_HAC_median_kcal_mol=float(same.affinity.median()-own.affinity),
                OLS_expected_affinity_at_same_HAC=float(fit.intercept+fit.slope*r.heavy_atoms),
                OLS_affinity_residual=float(own.affinity-fit.intercept-fit.slope*r.heavy_atoms)))
        for hac,g in frame.groupby('heavy_atoms'):
            hacs.append(dict(pose_selection=label,heavy_atoms=hac,n=len(g),median_affinity=float(g.affinity.median()),
                q25_affinity=float(g.affinity.quantile(.25)),q75_affinity=float(g.affinity.quantile(.75))))
    save(pd.DataFrame(correlations),'size_bias_statistics');save(pd.DataFrame(same_size),'candidate_same_size_comparison');save(pd.DataFrame(hacs),'affinity_by_heavy_atom_count')
    d['proposal_only_not_confirmed']=True
    save(d.sort_values('LE_rank_20'),'LE_ranked_20');save(d,'reviewed_20_candidates')
    # Plots contain every molecule: no subsampling, jitter, or silent outlier removal.
    plt.rcParams.update({'font.size':11,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})
    for label in ['best_affinity_all_9','CNNscore_best_pose','CNNscore_ge_0p80_best_affinity']:
        frame=selections[label];fit=linregress(frame.heavy_atoms,frame.affinity)
        fig,ax=plt.subplots(figsize=(10.5,7),layout='constrained')
        ax.scatter(frame.heavy_atoms,frame.affinity,s=9,alpha=.13,color='#596E7D',rasterized=True,label=f'All {len(frame):,} molecules')
        grid=np.asarray([frame.heavy_atoms.min(),frame.heavy_atoms.max()])
        ax.plot(grid,fit.intercept+fit.slope*grid,color='#D55E00',lw=2,label='Descriptive OLS trend')
        for track,color,marker in [('A','#0072B2','o'),('B','#009E73','^')]:
            labels=d[d.selection_track==track][['dock_id','candidate_label']]
            points=frame.merge(labels,on='dock_id');ax.scatter(points.heavy_atoms,points.affinity,c=color,marker=marker,s=45,edgecolor='white',linewidth=.5,zorder=4,label=f'Track {track} (same pose rule as plot)')
            for code in ['B01','B10','A09']:
                target=points[points.candidate_label==code]
                if len(target):
                    row=target.iloc[0];offset={'B01':(-55,-28),'B10':(-55,-30),'A09':(12,10)}[code]
                    ax.annotate(code,(row.heavy_atoms,row.affinity),xytext=offset,textcoords='offset points',arrowprops=dict(arrowstyle='-',color=color),fontsize=10,color=color)
        rho=spearmanr(frame.heavy_atoms,frame.affinity).statistic
        subtitle={'best_affinity_all_9':'Lowest affinity among all 9 saved poses; no CNNscore cutoff',
            'CNNscore_best_pose':'Original highest-CNNscore pose per molecule',
            'CNNscore_ge_0p80_best_affinity':'Lowest affinity among saved poses with CNNscore >= 0.80'}[label]
        ax.set(title=f'Affinity vs heavy-atom count | n = {len(frame):,}\n{subtitle}',xlabel='Heavy-atom count',ylabel='GNINA affinity (kcal/mol; lower is better)')
        ax.text(.03,.97,f'Spearman rho = {rho:.3f}\nPearson r = {fit.rvalue:.3f}\nOLS slope = {fit.slope:.3f} kcal/mol per atom\nOLS R-squared = {fit.rvalue**2:.3f}',transform=ax.transAxes,va='top',bbox=dict(facecolor='white',alpha=.85,edgecolor='#ddd'))
        ax.legend(loc='upper right',fontsize=9);ax.grid(alpha=.16)
        for ext in ['png','pdf']:fig.savefig(BASE/'figures'/f'affinity_vs_heavy_atoms_{label}.{ext}',dpi=220)
        plt.close(fig)
    ranked=d.sort_values('ligand_efficiency_docking')
    fig,ax=plt.subplots(figsize=(10,8.5),layout='constrained')
    colors=['#0072B2' if r.selection_track=='A' else '#009E73' for r in ranked.itertuples()]
    bars=ax.barh(np.arange(20),ranked.ligand_efficiency_docking,color=colors)
    for bar,r in zip(bars,ranked.itertuples()):
        if not r.pass_PAINS:bar.set_hatch('///');bar.set_edgecolor('#222')
        ax.text(r.ligand_efficiency_docking+.004,bar.get_y()+bar.get_height()/2,f'{r.ligand_efficiency_docking:.3f}',va='center',fontsize=9)
    ax.set_yticks(np.arange(20),ranked.candidate_label+' '+ranked.chembl_id)
    ax.axvline(.30,color='#D55E00',ls='--',label='Proposed review gate: LE >= 0.30')
    ax.set_xlim(0,.55);ax.set_xlabel('- Selected-pose affinity / heavy-atom count (kcal/mol/atom)')
    ax.set_title('Docking-derived ligand efficiency for all 20 candidates\nBlue: A; green: B; hatched: PAINS match');ax.legend(loc='lower right',fontsize=9)
    for ext in ['png','pdf']:fig.savefig(BASE/'figures'/f'ligand_efficiency_20.{ext}',dpi=220)
    plt.close(fig)
    assert all(sha(EXP.parent/p)==h for p,h in hashes.items())
    summary=dict(complete=True,created_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),
        n_candidates=20,heavy_atom_counts_verified_n=16276,LE_definition='-selected_pose_affinity/heavy_atoms; docking proxy, not experimental free energy',
        LE_quantiles={str(q):float(d.ligand_efficiency_docking.quantile(q)) for q in [0,.25,.5,.75,1]},
        heavy_atom_quantiles={str(q):float(d.heavy_atoms.quantile(q)) for q in [0,.25,.5,.75,1]},
        proposed_LE_cutoff=.3,PAINS_catalog_entries=480,PAINS_positive_n=int((~d.pass_PAINS).sum()),
        PAINS_positive_labels=d.loc[~d.pass_PAINS,'candidate_label'].tolist(),PAINS_match_rows=len(patterns),
        PAINS_existing_alerts_consistent=True,ADMET_endpoints=30,ADMET_reference_n=2579,
        existing_ADMET_policy_unchanged=True,ADMET_flags_independently_recomputed_and_identical=True,
        reference_calibration_reproduced=True,logS_cutoff=-4,final_selection_confirmed=False,
        proposed_primary_labels=['A09','B10'],proposed_loose_reserve_labels=['B08'],
        outputs_do_not_modify_original_20=True,source_sha256=hashes,PAINS_pattern_source=str(smarts_path),
        PAINS_pattern_source_sha256=sha(smarts_path),RDKit_version=rdBase.rdkitVersion,
        wide_ADMET_source=str(full_source.relative_to(EXP)),wide_ADMET_subset_sha256=sha(cached))
    write('analysis_summary.json',summary)
    print('FILTERS',pd.DataFrame(independent).to_string(index=False),flush=True)
    print('FUNNELS',pd.DataFrame(funnel).to_string(index=False),flush=True)
    print('B01',pd.DataFrame(same_size).query("candidate_label=='B01'").to_string(index=False),flush=True)
    print('LEVELS',json.dumps(level_summary),flush=True)

if __name__=='__main__':main()
