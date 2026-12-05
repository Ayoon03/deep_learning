"""Same-model approved-reference calibration; no model refit or final-candidate confirmation."""
from pathlib import Path
import ast,datetime,hashlib,json,math,platform,importlib.metadata
import joblib,numpy as np,pandas as pd
from scipy.stats import percentileofscore
from rdkit import Chem,rdBase
from rdkit.Chem import Descriptors as D,Crippen,Lipinski as L
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

BASE=Path(__file__).resolve().parent
EXP=BASE.parent
SOL=EXP/'solubility'
REF=EXP/'admet_ai_full/reference'
REVIEW=EXP/'final_candidates/review'
FEATURES=['MolWt','MolLogP','NumHDonors','NumHAcceptors','TPSA','NumRotatableBonds']
LEVELS=['loose','normal','strict']

def sha(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as f:
        for block in iter(lambda:f.read(4*1024*1024),b''):h.update(block)
    return h.hexdigest()

def save(df,name):
    df.to_csv(BASE/(name+'.csv'),index=False,encoding='utf-8-sig')
    df.to_parquet(BASE/(name+'.parquet'),index=False,compression='zstd')

def write(name,data):
    (BASE/name).write_text(json.dumps(data,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')

def stats(values,label):
    values=np.asarray(values,float)
    return dict(model=label,n=len(values),median_logS=float(np.median(values)),mean_logS=float(values.mean()),
        min_logS=float(values.min()),max_logS=float(values.max()),pass_logS_ge_neg4_n=int((values>=-4).sum()),
        pass_logS_ge_neg4_percent=float(100*np.mean(values>=-4)),
        **{f'quantile_{q}':float(np.quantile(values,q)) for q in [.01,.05,.1,.25,.5,.75,.9,.95,.99]})

def main():
    BASE.mkdir(exist_ok=True);(BASE/'figures').mkdir(exist_ok=True)
    source_paths=[SOL/'professor_solubility_model.joblib',SOL/'executed_training_ast.py',SOL/'metrics.json',
        SOL/'delaney_predictions_all_splits.csv',REF/'drugbank_2579_admet_2_0_1.csv',REF/'drugbank_approved_v1_3_1.csv',
        REF/'reference_reprediction_audit.json',EXP/'activity_model/benchmark_structures_and_membership.json',
        EXP/'activity_model/benchmark_source_audit.json',REVIEW/'reviewed_20_candidates.parquet',
        EXP/'admet_ai_full/filter_policy.json',EXP/'receptor/8S9A_ZSB_A901.sdf',
        EXP/'activity_model/raw/deucravacitinib_pubchem.json',EXP.parent/'predict.py']
    source_hashes={str(p.relative_to(EXP.parent)):sha(p) for p in source_paths}
    tree=ast.parse((SOL/'executed_training_ast.py').read_text(encoding='utf-8'))
    feat_node=next(n for n in tree.body if isinstance(n,ast.FunctionDef) and n.name=='feat')
    namespace=dict(D=D,Crippen=Crippen,L=L)
    exec(compile(ast.Module(body=[feat_node],type_ignores=[]),'original_feat_only','exec'),namespace)
    feat=namespace['feat'];model=joblib.load(SOL/'professor_solubility_model.joblib')
    reference=pd.read_csv(REF/'drugbank_2579_admet_2_0_1.csv',keep_default_na=False)
    original=pd.read_csv(REF/'drugbank_approved_v1_3_1.csv',keep_default_na=False)
    assert len(reference)==len(original)==2579
    for col in ['id','name','smiles']:assert reference[col].tolist()==original[col].tolist()
    assert reference.smiles.nunique()==2579
    benchmark=pd.DataFrame(json.loads((EXP/'activity_model/benchmark_structures_and_membership.json').read_text(encoding='utf-8')))
    assert benchmark.name.tolist()==['deucravacitinib','TAK-279']
    candidates=pd.read_parquet(REVIEW/'reviewed_20_candidates.parquet')
    assert len(candidates)==20 and candidates.dock_id.is_unique
    training=pd.read_csv(SOL/'delaney_predictions_all_splits.csv')
    with rdBase.BlockLogs():
        ref_mols=[Chem.MolFromSmiles(s) for s in reference.smiles]
        bench_mols=[Chem.MolFromSmiles(s) for s in benchmark.smiles]
        cand_mols=[Chem.MolFromSmiles(s) for s in candidates.model_smiles]
        train_mols=[Chem.MolFromSmiles(s) for s in training.loc[training.split=='train','smiles']]
    assert all(m is not None for m in ref_mols+bench_mols+cand_mols+train_mols)
    assert [Chem.MolToInchiKey(m) for m in bench_mols]==benchmark.InChIKey.tolist()
    with (EXP/'receptor/8S9A_ZSB_A901.sdf').open('rb') as handle:
        sdfmol=next(Chem.ForwardSDMolSupplier(handle,removeHs=True))
    assert Chem.MolToInchiKey(sdfmol)==benchmark.loc[1,'InChIKey']
    pub=json.loads((EXP/'activity_model/raw/deucravacitinib_pubchem.json').read_text())['PropertyTable']['Properties'][0]
    assert pub['InChIKey']==benchmark.loc[0,'InChIKey']
    assert any(a.GetIsotope()==2 for a in bench_mols[0].GetAtoms())
    xref=np.asarray([feat(m) for m in ref_mols],float)
    xbench=np.asarray([feat(m) for m in bench_mols],float)
    xcand=np.asarray([feat(m) for m in cand_mols],float)
    xtrain=np.asarray([feat(m) for m in train_mols],float)
    assert xref.shape==(2579,6) and np.isfinite(xref).all()
    # Predict identical six-descriptor vectors once, so duplicate inputs have identical floating-point outputs.
    allx=np.vstack([xref,xbench,xcand]);unique_x,inverse=np.unique(allx,axis=0,return_inverse=True)
    ally=model.predict(unique_x)[inverse]
    assert np.isfinite(ally).all()
    pred=ally[:2579];bpred=ally[2579:2581];cpred=ally[2581:]
    compatibility=np.abs(cpred-candidates.pred_logS_professor_log10_mol_L.to_numpy())
    assert compatibility.max()<1e-8
    refout=reference[['id','name','smiles']].copy()
    refout['canonical_smiles']=[Chem.MolToSmiles(m,isomericSmiles=True) for m in ref_mols]
    refout['InChIKey']=[Chem.MolToInchiKey(m) for m in ref_mols]
    refout['n_fragments']=[len(Chem.GetMolFrags(m)) for m in ref_mols]
    refout['professor_pred_logS']=pred
    refout['ADMET_AI_2_0_1_Solubility_AqSolDB']=reference.Solubility_AqSolDB.astype(float)
    refout['professor_pass_logS_ge_neg4']=pred>=-4
    refout['ADMET_pass_logS_ge_neg4']=refout.ADMET_AI_2_0_1_Solubility_AqSolDB>=-4
    inside=((xref>=xtrain.min(0))&(xref<=xtrain.max(0))).all(1)
    refout['within_training_descriptor_minmax_box']=inside
    refout['training_box_violations']=[';'.join(FEATURES[j] for j in range(6) if xref[i,j]<xtrain[:,j].min() or xref[i,j]>xtrain[:,j].max()) for i in range(2579)]
    train_smiles={Chem.MolToSmiles(m,isomericSmiles=True) for m in train_mols}
    refout['exact_structure_in_Delaney_training']=refout.canonical_smiles.isin(train_smiles)
    for i,name in enumerate(FEATURES):refout['feature_'+name]=xref[:,i]
    save(refout,'approved_2579_same_model_logS')
    ranges=pd.DataFrame(dict(feature=FEATURES,training_min=xtrain.min(0),training_max=xtrain.max(0),reference_min=xref.min(0),reference_max=xref.max(0)))
    save(ranges,'descriptor_ranges')
    bm=benchmark[['name','smiles','InChIKey','source_url']].copy()
    bm['professor_pred_logS']=bpred
    bm['pass_original_logS_ge_neg4']=bpred>=-4
    bm['professor_reference_percentile']=[float(percentileofscore(pred,v,kind='rank')) for v in bpred]
    bm['within_training_descriptor_minmax_box']=((xbench>=xtrain.min(0))&(xbench<=xtrain.max(0))).all(1)
    bm['exact_structure_in_Delaney_training']=[Chem.MolToSmiles(m,isomericSmiles=True) in train_smiles for m in bench_mols]
    ref_by_key=refout.set_index('InChIKey')
    for i,r in bm.iterrows():
        matches=refout[refout.InChIKey==r.InChIKey]
        bm.loc[i,'present_in_approved_2579_reference']=bool(len(matches))
        bm.loc[i,'reference_ids']=';'.join(matches.id)
        bm.loc[i,'ADMET_logS_from_exact_reference_match']=float(matches.ADMET_AI_2_0_1_Solubility_AqSolDB.iloc[0]) if len(matches) else np.nan
        if len(matches):assert abs(matches.professor_pred_logS.iloc[0]-r.professor_pred_logS)<1e-12
    # P25 is a reference-retention policy, not a target fitted to the candidate scores.
    rules=[dict(rule='original_neg4',reference_quantile=None,threshold=-4.0,target_reference_retention=None)]
    for q in [.1,.25,.5]:
        rules.append(dict(rule=f'reference_P{int(q*100)}',reference_quantile=q,
            threshold=float(np.quantile(pred,q,method='lower')),target_reference_retention=1-q))
    thresholds=[];combined=[];funnel=[]
    candidates['professor_pred_logS_recomputed']=cpred
    candidates['professor_approved_2579_percentile']=[float(percentileofscore(pred,v,kind='rank')) for v in cpred]
    candidates['ADMET_solubility_percentile_existing']=candidates.Solubility_AqSolDB_drugbank_approved_percentile
    for rule in rules:
        name=rule['rule'];threshold=rule['threshold']
        mask=cpred>=threshold;candidates['solubility_pass_'+name]=mask
        bm['pass_'+name]=bpred>=threshold
        item=dict(**rule,reference_pass_n=int((pred>=threshold).sum()),reference_n=2579,
            reference_pass_percent=float(100*np.mean(pred>=threshold)),candidate_solubility_pass_n=int(mask.sum()),
            candidate_solubility_fail_n=int((~mask).sum()),candidate_labels=';'.join(candidates.loc[mask,'candidate_label']),
            cutoff_percentile_in_reference=float(percentileofscore(pred,threshold,kind='rank')))
        thresholds.append(item)
        for level in LEVELS:
            col='combined_'+name+'_'+level
            candidates[col]=mask & candidates.pass_PAINS & candidates.pass_LE_ge_0p30 & candidates['pass_ADMET_'+level]
            final=candidates[candidates[col]]
            combined.append(dict(solubility_rule=name,logS_threshold=threshold,ADMET_level=level,
                solubility_pass_n=int(mask.sum()),combined_pass_n=len(final),combined_fail_n=20-len(final),
                labels=';'.join(final.candidate_label),chembl_ids=';'.join(final.chembl_id)))
            remaining=pd.Series(True,index=candidates.index)
            for stage,passed in [('solubility',mask),('ADMET',candidates['pass_ADMET_'+level]),('PAINS',candidates.pass_PAINS),('LE',candidates.pass_LE_ge_0p30)]:
                n=int(remaining.sum());failed=remaining&~passed;remaining &= passed
                funnel.append(dict(solubility_rule=name,ADMET_level=level,stage=stage,input_n=n,newly_excluded_n=int(failed.sum()),
                    remaining_n=int(remaining.sum()),excluded_labels=';'.join(candidates.loc[failed,'candidate_label'])))
    chosen=next(r for r in rules if r['rule']=='reference_P25')
    candidates['proposed_solubility_rule']='professor model approved-reference lower 25th percentile'
    candidates['proposed_logS_threshold']=chosen['threshold']
    candidates['proposed_solubility_pass']=candidates.solubility_pass_reference_P25
    candidates['final_selection_confirmed']=False
    candidates['review_status_solubility_updated']='new_solubility_rule_applied_for_review; final_candidates_not_confirmed'
    for level in LEVELS:
        candidates['proposed_all_criteria_'+level+'_updated']=candidates['combined_reference_P25_'+level]
    save(bm,'benchmark_drugs_logS')
    save(pd.DataFrame(thresholds),'solubility_threshold_comparison')
    save(pd.DataFrame(combined),'combined_candidate_counts')
    save(pd.DataFrame(funnel),'sequential_filter_counts')
    save(candidates,'candidates_20_updated_solubility')
    save(candidates[candidates.proposed_solubility_pass],'solubility_only_pass_13')
    for level in LEVELS:
        save(candidates[candidates['combined_reference_P25_'+level]].sort_values('affinity'),'proposed_'+level+'_updated')
    distribution=pd.DataFrame([stats(pred,'professor_saved_MLP'),stats(refout.ADMET_AI_2_0_1_Solubility_AqSolDB,'ADMET_AI_2_0_1_AqSolDB')])
    save(distribution,'reference_distribution_summary')
    # Sensitivity only: keep all 2,579 reference entries in the primary result.
    sensitivity=[]
    subsets={'all_2579':np.ones(2579,bool),'within_training_descriptor_ranges':inside,
        'single_fragment_only':refout.n_fragments.to_numpy()==1,
        'single_fragment_and_within_ranges':inside & (refout.n_fragments.to_numpy()==1)}
    for label,mask in subsets.items():
        values=pred[mask];cut=float(np.quantile(values,.25,method='lower'));passing=cpred>=cut
        for level in LEVELS:
            final=passing & candidates.pass_PAINS & candidates.pass_LE_ge_0p30 & candidates['pass_ADMET_'+level]
            sensitivity.append(dict(reference_scope=label,reference_n=int(mask.sum()),median_logS=float(np.median(values)),
                percent_ge_neg4=float(100*np.mean(values>=-4)),P25_threshold=cut,ADMET_level=level,
                candidate_sol_pass_n=int(passing.sum()),combined_n=int(final.sum()),labels=';'.join(candidates.loc[final,'candidate_label'])))
    save(pd.DataFrame(sensitivity),'reference_scope_sensitivity')
    excluded=refout[~inside | (refout.n_fragments>1)]
    save(excluded,'reference_domain_or_multifragment_flags')
    # Full-range plots preserve the strongly extrapolated tail rather than clipping predictions.
    plt.rcParams.update({'font.size':11,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})
    fig,axes=plt.subplots(1,2,figsize=(14,5.5),layout='constrained')
    for ax,vals,title,color in [(axes[0],pred,'Same professor model','#0072B2'),
            (axes[1],refout.ADMET_AI_2_0_1_Solubility_AqSolDB.to_numpy(),'ADMET-AI 2.0.1 / AqSolDB','#009E73')]:
        bins=np.arange(math.floor(vals.min()),math.ceil(vals.max())+.5,.5)
        ax.hist(vals,bins=bins,color=color,alpha=.82,weights=np.ones(len(vals))*100/len(vals),edgecolor='white',lw=.4)
        ax.axvline(-4,color='#D55E00',ls='--',lw=2,label='Original threshold: -4')
        ax.axvline(np.median(vals),color='#222',ls=':',lw=1.5,label=f'Median {np.median(vals):.3f}')
        if ax is axes[0]:ax.axvline(chosen['threshold'],color='#CC79A7',lw=2,label=f'Proposed P25: {chosen["threshold"]:.3f}')
        ax.set(title=f'{title}\nAll 2,579 frozen reference entries',xlabel='Predicted logS (log10 mol/L)',ylabel='Reference entries per bin (%)')
        ax.legend(fontsize=9)
    for ext in ['png','pdf']:fig.savefig(BASE/'figures'/f'approved_logS_distributions_full_range.{ext}',dpi=220)
    plt.close(fig)
    fig,axes=plt.subplots(1,2,figsize=(14,6),layout='constrained')
    for vals,label,color in [(pred,'Professor model','#0072B2'),(refout.ADMET_AI_2_0_1_Solubility_AqSolDB.to_numpy(),'ADMET-AI AqSolDB','#009E73')]:
        axes[0].step(np.sort(vals),np.arange(1,len(vals)+1)/len(vals)*100,where='post',label=label,color=color,lw=2)
    axes[0].axvline(-4,color='#D55E00',ls='--',label='Original -4')
    axes[0].axvline(chosen['threshold'],color='#CC79A7',ls='--',label='Professor reference P25')
    axes[0].set(xlim=(-12,3),ylim=(0,100),xlabel='Predicted logS',ylabel='Cumulative reference entries (%)',
        title=f'Central-range CDF; no rows removed\nProfessor predictions below -12: {int((pred< -12).sum())}')
    axes[0].legend(fontsize=9);axes[0].grid(alpha=.15)
    axes[1].hist(pred,bins=np.arange(-12,3.25,.25),weights=np.ones(len(pred))*100/len(pred),color='#0072B2',alpha=.65)
    axes[1].axvline(-4,color='#D55E00',ls='--',lw=2,label='Original -4')
    axes[1].axvline(chosen['threshold'],color='#CC79A7',ls='--',lw=2,label=f'P25 {chosen["threshold"]:.3f}')
    for value,name,color in zip(bpred,bm.name,['#222','#E69F00']):axes[1].axvline(value,color=color,lw=2,label=f'{name}: {value:.3f}')
    axes[1].set(xlim=(-12,3),xlabel='Professor-model predicted logS',ylabel='All reference entries per bin (%)',
        title=f'Central-range detail and benchmark drugs\nOutside view: {int(((pred< -12)|(pred>3)).sum())} entries; full-range plot provided')
    axes[1].legend(fontsize=9)
    for ext in ['png','pdf']:fig.savefig(BASE/'figures'/f'approved_logS_CDF_and_benchmarks.{ext}',dpi=220)
    plt.close(fig)
    fig,ax=plt.subplots(figsize=(11,8),layout='constrained')
    ordered=candidates.sort_values('professor_pred_logS_recomputed')
    y=np.arange(20);colors=np.where(ordered.selection_track=='A','#0072B2','#009E73')
    ax.scatter(ordered.professor_pred_logS_recomputed,y,c=colors,s=65,zorder=3)
    ax.set_yticks(y,ordered.candidate_label+' '+ordered.chembl_id)
    ax.axvline(-4,color='#D55E00',ls='--',label='Original >= -4: 5/20')
    ax.axvline(chosen['threshold'],color='#CC79A7',ls='--',label=f'New P25 >= {chosen["threshold"]:.3f}: 13/20')
    for yi,val in zip(y,ordered.professor_pred_logS_recomputed):ax.text(val+.03,yi,f'{val:.3f}',va='center',fontsize=8)
    ax.set(xlabel='Same saved professor-model logS (higher is more soluble)',title='Solubility-only re-screening of the original 20 candidates')
    ax.grid(axis='x',alpha=.15);ax.legend(loc='lower right',fontsize=9)
    for ext in ['png','pdf']:fig.savefig(BASE/'figures'/f'candidate_logS_old_vs_new.{ext}',dpi=220)
    plt.close(fig)
    assert all(sha(EXP.parent/p)==h for p,h in source_hashes.items())
    audit=dict(complete=True,created_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),
        model_retrained=False,same_saved_model=True,feature_function_original_AST_only=True,
        professor_model_sha256=sha(SOL/'professor_solubility_model.joblib'),feature_order=FEATURES,
        reference_n=2579,reference_identity_order_and_SMILES_match_frozen_source=True,
        reference_invalid_molecules=0,reference_missing_predictions=0,
        reference_multifragment_n=int((refout.n_fragments>1).sum()),reference_outside_training_descriptor_ranges_n=int((~inside).sum()),
        reference_exact_structure_overlap_with_Delaney_training_n=int(refout.exact_structure_in_Delaney_training.sum()),
        all_reference_predictions_retained_unclipped=True,reference_standardization_changed=False,
        ADMET_values_source='Existing ADMET-AI 2.0.1 re-predictions of frozen 2,579 structures; no v1.3.1 prediction values reused',
        ADMET_inference_performed=False,old20_prediction_max_abs_difference=float(compatibility.max()),
        benchmark_structure_identity_verified=True,deucravacitinib_deuterium_preserved=True,
        percentile_method='scipy.stats.percentileofscore(kind=rank); reference quantile method=lower; inclusive raw cutoff',
        proposed_rule='reference_P25',proposed_professor_logS_threshold=chosen['threshold'],
        rule_reason='Replace an approximately median approved-reference cut with 75% reference retention, reusing prior normal-tier coverage policy; not fitted to candidate labels or measured solubility',
        original_threshold=-4.0,prior_ADMET_policy_unchanged=True,PAINS_and_LE_rules_unchanged=True,
        final_candidates_confirmed=False,scientific_scope='Reference-distribution and benchmark sanity check, not independent measured-solubility accuracy validation',
        source_sha256=source_hashes,versions=dict(python=platform.python_version(),rdkit=rdBase.rdkitVersion,numpy=np.__version__,pandas=pd.__version__,
            **{p:importlib.metadata.version(p) for p in ['scikit-learn','joblib','scipy','matplotlib']}))
    write('preparation_and_prediction_audit.json',audit)
    write('proposed_solubility_policy.json',dict(rule='professor_model_approved_reference_P25',operator='>=',
        logS_threshold=chosen['threshold'],unit='log10(mol/L)',reference_rows=2579,reference_model_sha256=audit['professor_model_sha256'],
        target_reference_retention=.75,actual_reference_retained=int((pred>=chosen['threshold']).sum()),
        reference_percentile_preferred_direction='higher',calibration='empirical lower 25th quantile, ties retained',
        status='applied_for_requested_reanalysis; final_candidates_not_confirmed',
        is_experimental_solubility_validation=False,is_clinical_or_regulatory_threshold=False))
    print(distribution[['model','n','median_logS','pass_logS_ge_neg4_n','pass_logS_ge_neg4_percent']].to_string(index=False))
    print(bm[['name','professor_pred_logS','professor_reference_percentile','pass_original_logS_ge_neg4','pass_reference_P25']].to_string(index=False))
    print(pd.DataFrame(combined).query("solubility_rule=='reference_P25'").to_string(index=False))
    print(pd.DataFrame(sensitivity).query("ADMET_level=='strict'").to_string(index=False))

if __name__=='__main__':main()
