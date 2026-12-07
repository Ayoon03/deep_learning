"""Apply unchanged professor model, PAINS, LE, and 447-reference similarity."""
from pathlib import Path
import ast,datetime,hashlib,json,sys
import joblib,numpy as np,pandas as pd
from scipy.stats import percentileofscore
from rdkit import Chem,DataStructs,rdBase,RDLogger
from rdkit.Chem import Descriptors as D,Crippen,Lipinski as L,FilterCatalog

B=Path(__file__).resolve().parent
EXP=B.parents[1]
ROOT=EXP.parent
sys.path.insert(0,str(EXP/'activity_model'))
from model_features import GENERATOR,scaffold


def sha(path):
    with Path(path).open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()


def save(frame,name):
    frame.to_parquet(B/(name+'.parquet'),index=False,compression='zstd')
    frame.to_csv(B/(name+'.csv'),index=False,encoding='utf-8-sig')


def main():
    RDLogger.DisableLog('rdApp.*')
    B.mkdir(parents=True,exist_ok=True)
    assert rdBase.rdkitVersion=='2026.03.6'
    paths=[B.parent/'analysis/generated_selected_poses_CNNscore_ge_0p80.parquet',
        EXP/'solubility/professor_solubility_model.joblib',EXP/'solubility/executed_training_ast.py',
        EXP/'solubility_validation/approved_2579_same_model_logS.parquet',
        EXP/'final_selection/final_candidates_5.parquet',EXP/'final_selection/selection_policy.json',
        EXP/'activity_model/full_ro5_screen/similarity_references.json',EXP/'activity_model/model_features.py']
    hashes={str(p.relative_to(ROOT)).replace('\\','/'):sha(p) for p in paths}
    rows=pd.read_parquet(paths[0]);assert len(rows)==946 and rows.generated_id.is_unique
    ref=pd.read_parquet(paths[3]);assert len(ref)==2579
    baseline=pd.read_parquet(paths[4]);policy=json.loads(paths[5].read_text(encoding='utf-8'))
    refs=json.loads(paths[6].read_text(encoding='utf-8'))
    refs=[r for r in refs if r['domain']=='JH2'];assert len(refs)==447
    reference_fps=[GENERATOR.GetFingerprint(Chem.MolFromSmiles(r['model_smiles'])) for r in refs]
    tree=ast.parse(paths[2].read_text(encoding='utf-8'))
    node=next(n for n in tree.body if isinstance(n,ast.FunctionDef) and n.name=='feat')
    ns=dict(D=D,Crippen=Crippen,L=L)
    exec(compile(ast.Module(body=[node],type_ignores=[]),'original_feat_only','exec'),ns)
    feat=ns['feat'];model=joblib.load(paths[1])
    params=FilterCatalog.FilterCatalogParams();params.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.PAINS)
    catalog=FilterCatalog.FilterCatalog(params);assert catalog.GetNumEntries()==480
    mols=[Chem.MolFromSmiles(s) for s in rows.smiles]
    oldmols=[Chem.MolFromSmiles(s) for s in baseline.model_smiles]
    assert all(m is not None for m in mols+oldmols)
    x=np.asarray([feat(m) for m in mols+oldmols],dtype=float)
    assert x.shape==(951,6) and np.isfinite(x).all()
    unique_x,inverse=np.unique(x,axis=0,return_inverse=True)
    pred=model.predict(unique_x)[inverse];assert np.isfinite(pred).all()
    old_delta=np.abs(pred[946:]-baseline.professor_pred_logS_recomputed.to_numpy())
    assert old_delta.max()<1e-8
    result=rows.copy()
    result['professor_pred_logS_recomputed']=pred[:946]
    result['professor_approved_2579_percentile']=[percentileofscore(ref.professor_pred_logS.to_numpy(),v,kind='rank') for v in pred[:946]]
    result['heavy_atoms_recomputed']=[m.GetNumHeavyAtoms() for m in mols]
    le=-result.affinity/result.heavy_atoms_recomputed
    assert np.max(np.abs(le-result.ligand_efficiency_docking))<1e-12
    result['ligand_efficiency_docking']=le
    result['PAINS_patterns_recomputed']=[json.dumps(sorted({p.GetDescription() for p in catalog.GetMatches(m)})) for m in mols]
    result['pass_PAINS']=result.PAINS_patterns_recomputed.eq('[]')
    result['bm_scaffold_recomputed']=[scaffold(s) for s in result.smiles]
    assert result.bm_scaffold_recomputed.tolist()==result.bemis_murcko_scaffold.tolist()
    maxima=[];nearest=[]
    for m in mols:
        sim=DataStructs.BulkTanimotoSimilarity(GENERATOR.GetFingerprint(m),reference_fps)
        k=int(np.argmax(sim));maxima.append(sim[k]);nearest.append(refs[k]['monomer_ids'])
    result['max_tanimoto_jh2_447']=maxima
    result['nearest_jh2_monomer_ids']=nearest
    oldsim=[max(DataStructs.BulkTanimotoSimilarity(GENERATOR.GetFingerprint(m),reference_fps)) for m in oldmols]
    sim_delta=np.abs(np.asarray(oldsim)-baseline.max_tanimoto_jh2_447.to_numpy())
    assert sim_delta.max()<1e-6
    cut=policy['solubility_logS_threshold']
    assert abs(cut-float(np.quantile(ref.professor_pred_logS,.25,method='lower')))<1e-12
    result['pass_solubility_P25']=result.professor_pred_logS_recomputed>=cut
    result['pass_LE_ge_0p30']=result.ligand_efficiency_docking>=policy['ligand_efficiency_min']
    result['final_selection_confirmed']=False
    save(result,'chemistry_946')
    audit=dict(complete=True,created_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),rows=len(result),
        model_retrained=False,same_professor_saved_model=True,features_from_original_AST_only=True,
        original_5_logS_max_absolute_difference=float(old_delta.max()),
        original_5_Tanimoto_max_absolute_difference=float(sim_delta.max()),
        logS_cutoff_full_precision=cut,logS_cutoff_user_display=-5.407032,
        rounding_changes_pass_count=int((result.pass_solubility_P25!=(result.professor_pred_logS_recomputed>=-5.407032)).sum()),
        solubility_pass_n=int(result.pass_solubility_P25.sum()),PAINS_pass_n=int(result.pass_PAINS.sum()),LE_pass_n=int(result.pass_LE_ge_0p30.sum()),
        similarity_reference_n=447,similarity='Morgan radius2,2048bits,includeChirality=True; max over frozen known JH2 actives',
        RDKit=rdBase.rdkitVersion,source_hashes=hashes,source_hashes_unchanged=all(sha(ROOT/k)==v for k,v in hashes.items()))
    (B/'chemistry_audit.json').write_text(json.dumps(audit,indent=2,ensure_ascii=False),encoding='utf-8')
    print(json.dumps(audit,ensure_ascii=True),flush=True)


if __name__=='__main__':main()
