"""Attach existing ADMET and solubility predictions to four exploratory lists."""
from analyze import *
import ast,joblib
import polars as pl
from rdkit import Chem,rdBase
from rdkit.Chem import Descriptors as D,Crippen,Lipinski as L

ENDPOINTS=['hERG','DILI','AMES','ClinTox','Caco2_Wang','HIA_Hou','Bioavailability_Ma',
    'Pgp_Broccatelli','CYP3A4_Veith','CYP2D6_Veith','Solubility_AqSolDB']

def main():
    union=pd.read_parquet(BASE/'top200_union_membership.parquet')
    ids=union.chembl_id.tolist();assert len(union)==376 and union.dock_id.is_unique
    source=EXP/'admet_ai_full/admet_ai_ro5_all.parquet'
    endpoint_cols=ENDPOINTS+[c+'_drugbank_approved_percentile' for c in ENDPOINTS]
    cols=['chembl_id','model_smiles','admet_status','admet_error','logP','tpsa','QED','PAINS_alert','BRENK_alert','NIH_alert']+endpoint_cols
    admet=pl.scan_parquet(source).filter(pl.col('chembl_id').is_in(ids)).select(cols).collect(engine='streaming').to_pandas()
    assert len(admet)==len(ids) and admet.chembl_id.is_unique
    check=union[['chembl_id','model_smiles']].merge(admet[['chembl_id','model_smiles']],on='chembl_id',validate='one_to_one')
    assert (check.model_smiles_x==check.model_smiles_y).all()
    assert (admet.admet_status=='ok').all(),admet.admet_status.value_counts().to_dict()
    assert np.isfinite(admet[endpoint_cols].to_numpy(dtype=float)).all()
    sol=pd.read_parquet(EXP/'solubility/solubility_predictions.parquet')
    assert sol.groupby('model_smiles').pred_logS.nunique().max()==1
    cached=sol.drop_duplicates('model_smiles').set_index('model_smiles').pred_logS
    props=union[['dock_id','chembl_id','model_smiles']].copy()
    props['pred_logS']=props.model_smiles.map(cached)
    props['logS_source']=np.where(props.pred_logS.notna(),'existing_professor_model_prediction','new_inference_same_saved_model')
    missing=props.pred_logS.isna()
    training_source=EXP/'solubility/executed_training_ast.py'
    tree=ast.parse(training_source.read_text(encoding='utf-8'))
    feature_node=next(n for n in tree.body if isinstance(n,ast.FunctionDef) and n.name=='feat')
    ns=dict(D=D,Crippen=Crippen,L=L)
    exec(compile(ast.Module(body=[feature_node],type_ignores=[]),str(training_source),'exec'),ns)
    model_path=EXP/'solubility/professor_solubility_model.joblib';model=joblib.load(model_path)
    # Check compatibility of current descriptors/inference against already saved predictions.
    check_rows=sol.drop_duplicates('model_smiles').sample(100,random_state=20261203)
    check_x=np.asarray([ns['feat'](Chem.MolFromSmiles(s)) for s in check_rows.model_smiles])
    differences=model.predict(check_x)-check_rows.pred_logS.to_numpy()
    if missing.any():
        mols=[Chem.MolFromSmiles(s) for s in props.loc[missing,'model_smiles']]
        assert all(m is not None for m in mols)
        values=model.predict(np.asarray([ns['feat'](m) for m in mols]))
        props.loc[missing,'pred_logS']=values
    assert np.isfinite(props.pred_logS).all()
    props.to_parquet(BASE/'top200_union_solubility.parquet',index=False,compression='zstd')
    enriched=[]
    for cutoff in CUTOFFS:
        top=pd.read_parquet(BASE/'top200'/('unenriched_'+tag(cutoff)+'.parquet'))
        top=top.merge(props[['dock_id','pred_logS','logS_source']],on='dock_id',validate='one_to_one')
        top=top.merge(admet.drop(columns='model_smiles'),on='chembl_id',validate='one_to_one')
        top=top.rename(columns={'rank':'selected_pose_rank_in_original_CNN_order','cohort':'membership_group',
            'pred_logS':'pred_logS_professor_log10_mol_L'})
        top['analysis_only_not_final_candidate']=True
        top['DrugBank_reference_n']=2579
        first=['analysis_rank','chembl_id','all_chembl_ids','dock_id','membership_group','CNNscore_cutoff',
            'affinity','CNNscore','CNNaffinity','selected_pose_rank_in_original_CNN_order',
            'pred_logS_professor_log10_mol_L','logS_source']
        remaining=['jh2_mixed_classifier_score','max_tanimoto_jh2_447','molecular_weight','heavy_atoms','rotatable_bonds',
            'logP','tpsa','QED','PAINS_alert','BRENK_alert','NIH_alert']+endpoint_cols+[
            'DrugBank_reference_n','in_primary','in_similarity_control','analysis_only_not_final_candidate',
            'model_smiles','pose_file','sdf_record_index','admet_status','admet_error']
        top=top[first+remaining].sort_values('analysis_rank')
        assert len(top)==200 and top.dock_id.is_unique and (top.CNNscore>=cutoff).all()
        assert top.affinity.is_monotonic_increasing
        assert not top[['pred_logS_professor_log10_mol_L']+endpoint_cols].isna().any().any()
        save(top,'top200/top200_CNNscore_ge_'+tag(cutoff));enriched.append(top)
    save(pd.concat(enriched,ignore_index=True),'top200/all_four_lists_800_rows')
    directions=pd.read_parquet(EXP/'admet_ai/endpoint_directions.parquet')
    directions=directions[directions.endpoint.isin(ENDPOINTS)].copy()
    directions['applied_as_filter_in_this_analysis']=False
    save(directions,'included_ADMET_directions')
    audit=dict(all_four_lists_n=200,stacked_rows=800,distinct_structures=len(union),
        ADMET_source='admet_ai_full/admet_ai_ro5_all.parquet',ADMET_model_version='2.0.1',
        drugbank_reference_n=2579,ADMET_new_inference_performed=False,ADMET_missing_rows=0,
        solubility_reused_n=int((~missing).sum()),solubility_new_inference_n=int(missing.sum()),
        solubility_model_retrained=False,solubility_feature_source='Original feat function AST only; training statements not executed',
        solubility_model_sha256=sha(model_path),solubility_feature_script_sha256=sha(training_source),
        existing_prediction_compatibility_check_n=100,
        compatibility_max_abs_logS_difference=float(np.abs(differences).max()),
        compatibility_mean_abs_logS_difference=float(np.abs(differences).mean()),
        current_RDKit=rdBase.rdkitVersion,original_RDKit='2026.3.6',
        solubility_units='log10(mol/L); higher / less negative is more soluble',
        filtering='Only CNNscore applied to poses. No solubility or ADMET filtering; no final candidates selected',
        source_sha256={str(p.relative_to(EXP)):sha(p) for p in [source,EXP/'solubility/solubility_predictions.parquet',EXP/'admet_ai/endpoint_directions.parquet']},
        created_utc=utc())
    write('annotation_audit.json',audit);print(json.dumps(audit),flush=True)

if __name__=='__main__':main()
