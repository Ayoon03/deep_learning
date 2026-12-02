"""Execute the professor's unchanged training AST; replace only candidate I/O and omit filtering."""
from pathlib import Path
import ast, csv, datetime, hashlib, importlib.metadata as metadata, json, os, shutil
import joblib
import numpy as np
import pandas as pd
from rdkit import Chem

BASE=Path(__file__).resolve().parent
ROOT=BASE.parent.parent
PROFESSOR=ROOT/'predict.py'
DATA=ROOT/'delaney-processed.csv'
INPUT=BASE.parent/'activity_model/candidate_analysis/organic_candidates_with_regression.parquet'

def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def write(path,obj):path.write_text(json.dumps(obj,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')

def main():
    os.chdir(ROOT)
    code=PROFESSOR.read_text(encoding='utf-8-sig'); original_hash=sha(PROFESSOR); data_hash=sha(DATA)
    parsed=ast.parse(code,filename=str(PROFESSOR));training_nodes=[]
    for node in parsed.body:
        training_nodes.append(node)
        if isinstance(node,ast.Assign) and any(isinstance(t,ast.Name) and t.id=='mae' for t in node.targets):break
    else:raise RuntimeError('Original training boundary mae not found')
    selected=ast.Module(body=training_nodes,type_ignores=[])
    ns={};exec(compile(selected,str(PROFESSOR),'exec'),ns)
    model=ns['model'];mae=float(ns['mae']);tr=ns['tr'];te=ns['te']
    assert not set(np.asarray(ns['group'])[tr]) & set(np.asarray(ns['group'])[te])
    candidates=pd.read_parquet(INPUT)
    assert len(candidates)==14322 and candidates.chembl_id.is_unique
    mols=[Chem.MolFromSmiles(s) for s in candidates.model_smiles]
    assert all(m is not None for m in mols)
    features=np.asarray([ns['feat'](m) for m in mols])
    assert features.shape==(14322,6) and np.isfinite(features).all()
    candidates['pred_logS']=model.predict(features)
    assert np.isfinite(candidates.pred_logS).all()
    candidates.to_parquet(BASE/'candidates_14322_logS.parquet',index=False,compression='zstd')
    candidates[['chembl_id','source_row_number','model_smiles','pred_logS']].to_parquet(BASE/'solubility_predictions.parquet',index=False,compression='zstd')
    reference=pd.DataFrame(ns['train']);reference['row_number']=np.arange(len(reference))
    reference['split']='train';reference.loc[te,'split']='heldout'
    reference['scaffold']=ns['group'];reference['observed_logS']=ns['y'];reference['pred_logS']=model.predict(ns['X'])
    reference.to_csv(BASE/'delaney_predictions_all_splits.csv',index=False,encoding='utf-8-sig')
    reference.iloc[te].to_csv(BASE/'heldout_predicted_vs_observed.csv',index=False,encoding='utf-8-sig')
    joblib.dump(model,BASE/'professor_solubility_model.joblib')
    shutil.copyfile(PROFESSOR,BASE/'predict_original.py');shutil.copyfile(DATA,BASE/'delaney-processed.csv')
    (BASE/'executed_training_ast.py').write_text(ast.unparse(selected)+'\n',encoding='utf-8')
    mlp=model.steps[-1][1]
    audit=dict(source='User-provided professor predict.py + delaney-processed.csv',
        source_predict_sha256=original_hash,source_data_sha256=data_hash,
        baseline_execution='Unmodified AST prefix from original predict.py, ending at mae assignment; original candidate/output/filter statements not executed',
        feature_order=['MolWt','MolLogP','NumHDonors','NumHAcceptors','TPSA','NumRotatableBonds'],
        split=dict(method='GroupShuffleSplit by RDKit Murcko scaffold',n_splits=1,test_size=.2,random_state=13,
            train_n=len(tr),heldout_n=len(te),scaffold_overlap=0),
        pipeline=['StandardScaler fitted on training rows','MLPRegressor hidden_layer_sizes=(32,16), early_stopping=True, max_iter=1000, random_state=13'],
        early_stopping_note='Original sklearn MLP internal validation_fraction=0.1 and random internal split preserved; outer heldout remains scaffold-disjoint',
        actual_iterations=int(mlp.n_iter_),training_rows=len(ns['y']),MAE=mae,MAE_units='log10 mol/L',
        professor_reference_MAE=.70,difference_from_reference=mae-.70,reference_comparison='lower' if mae<.70 else 'equal' if mae==.70 else 'higher',
        model_used_for_candidates='Same training-fold fitted pipeline as MAE evaluation; no all-data refit',
        candidate_input='model_smiles from retained primary candidates; professor feat function applied directly',
        candidate_rows=14322,output_column='pred_logS',units='log10 mol/L',direction='Higher / less negative means greater aqueous solubility',
        no_filtering=True,no_logS_threshold_applied=True,original_script_and_dataset_unchanged=sha(PROFESSOR)==original_hash and sha(DATA)==data_hash,
        candidate_source_sha256=sha(INPUT),versions={p:metadata.version(p) for p in ['scikit-learn','rdkit','numpy','pandas']},
        prediction_summary=candidates.pred_logS.describe().to_dict(),
        output_sha256=sha(BASE/'candidates_14322_logS.parquet'),created_utc=datetime.datetime.now(datetime.timezone.utc).isoformat())
    write(BASE/'metrics.json',audit)
    readme=f'''# 교수님 방식 용해도 모델

프로젝트 루트의 `predict.py`와 `delaney-processed.csv`를 그대로 사용했다. 원본 코드는 수정하지 않았다. `predict.py`의 import·특징 함수·학습·MAE 계산 부분을 원본 AST에서 그대로 실행하고, 입력 후보와 출력 부분만 별도 스크립트에서 처리했다.

- 학습 데이터: Delaney/ESOL {len(ns['y']):,}개, 실측 `measured log solubility in mols per litre`.
- 특징 6개: 분자량, MolLogP, HBD, HBA, TPSA, 회전 가능 결합 수.
- 분할: Bemis–Murcko 골격 GroupShuffleSplit, test_size=0.2, random_state=13; 학습 {len(tr)}개·heldout {len(te)}개, 골격 겹침 0.
- 모델: StandardScaler + MLPRegressor((32,16), early_stopping=True, max_iter=1000, random_state=13). 교수님 설정을 유지했으며 내부 조기 종료용 분할은 sklearn 기본 무작위 분할이다. 최종 외부 평가 집합은 골격 분할이다.
- **heldout MAE = {mae:.6f} log 단위**. 교수님 기준값 **0.70** 대비 **{mae-.70:+.6f}**. 같은 방식의 현재 환경 재현값이며 소프트웨어 버전에 따라 수치가 달라질 수 있다.
- 후보에는 평가에 사용한 학습-fold 모델 그대로 적용했다. 전체 Delaney로 재학습하지 않았다.
- 입력: 이전 분석에서 유지한 후보 **14,322개**의 `model_smiles`.
- 출력: `pred_logS`, log10(mol/L). **값이 높을수록(덜 음수일수록) 용해도가 높다.**
- **용해도 필터링은 수행하지 않았다.** 교수님 원본 출력의 −4 기준과 통과 열은 새로 적용하거나 생성하지 않았다.

파일: `candidates_14322_logS.parquet`(기존 후보 열 + logS), `solubility_predictions.parquet`(식별자 + logS), `metrics.json`, `professor_solubility_model.joblib`, `heldout_predicted_vs_observed.csv`, `delaney_predictions_all_splits.csv`. `predict_original.py`와 데이터 사본, `executed_training_ast.py`로 정확한 재현 경계를 남겼다.

버전: `{json.dumps(audit['versions'])}`. 원본과 출력 SHA-256은 metrics.json에 있다. 이 모델은 용해도 예측 모델이며 TYK2 활성이나 독성 판정 모델이 아니다.

출처: 사용자 제공 교수님 코드와 CSV; 공개 데이터의 배포 경로는 [DeepChem Delaney CSV](https://github.com/deepchem/deepchem/blob/master/datasets/delaney-processed.csv). 학습에는 다운로드 대체본이 아닌 제공 CSV를 사용했다. scikit-learn 스킬의 재현·평가 기록 절차를 적용했으며 소프트웨어 스킬 출처는 Kassis et al. (2026), [Scientific Agent Skills](https://doi.org/10.48550/arXiv.2609.00065)다.

재현: 프로젝트 루트에서 `python experiment/solubility/run_solubility.py`.
'''
    (BASE/'README.md').write_text(readme,encoding='utf-8')
    print(json.dumps(audit,ensure_ascii=False),flush=True)

if __name__=='__main__':main()
