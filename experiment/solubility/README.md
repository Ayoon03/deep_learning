# 교수님 방식 용해도 모델

> 2026-12-05 후속 분석: 같은 저장 모델을 승인 참조 2,579개와 deucravacitinib·TAK-279에 적용하여 −4 기준을 검토했다. [용해도 기준 재검토 README](../solubility_validation/README.md)에 P25 경계와 원래 20개 재선별 결과를 기록했다. 아래 내용은 최초 모델 준비 기록이며 원본 모델·predict.py는 그대로 보존했다.

프로젝트 루트의 `predict.py`와 `delaney-processed.csv`를 그대로 사용했다. 원본 코드는 수정하지 않았다. `predict.py`의 import·특징 함수·학습·MAE 계산 부분을 원본 AST에서 그대로 실행하고, 입력 후보와 출력 부분만 별도 스크립트에서 처리했다.

- 학습 데이터: Delaney/ESOL 1,128개, 실측 `measured log solubility in mols per litre`.
- 특징 6개: 분자량, MolLogP, HBD, HBA, TPSA, 회전 가능 결합 수.
- 분할: Bemis–Murcko 골격 GroupShuffleSplit, test_size=0.2, random_state=13; 학습 1025개·heldout 103개, 골격 겹침 0.
- 모델: StandardScaler + MLPRegressor((32,16), early_stopping=True, max_iter=1000, random_state=13). 교수님 설정을 유지했으며 내부 조기 종료용 분할은 sklearn 기본 무작위 분할이다. 최종 외부 평가 집합은 골격 분할이다.
- **heldout MAE = 0.700406 log 단위**. 교수님 기준값 **0.70** 대비 **+0.000406**. 같은 방식의 현재 환경 재현값이며 소프트웨어 버전에 따라 수치가 달라질 수 있다.
- 후보에는 평가에 사용한 학습-fold 모델 그대로 적용했다. 전체 Delaney로 재학습하지 않았다.
- 입력: 이전 분석에서 유지한 후보 **14,322개**의 `model_smiles`.
- 출력: `pred_logS`, log10(mol/L). **값이 높을수록(덜 음수일수록) 용해도가 높다.**
- **용해도 필터링은 수행하지 않았다.** 교수님 원본 출력의 −4 기준과 통과 열은 새로 적용하거나 생성하지 않았다.

파일: `candidates_14322_logS.parquet`(기존 후보 열 + logS), `solubility_predictions.parquet`(식별자 + logS), `metrics.json`, `professor_solubility_model.joblib`, `heldout_predicted_vs_observed.csv`, `delaney_predictions_all_splits.csv`. `predict_original.py`와 데이터 사본, `executed_training_ast.py`로 정확한 재현 경계를 남겼다.

버전: `{"scikit-learn": "1.9.1", "rdkit": "2026.3.6", "numpy": "2.5.3", "pandas": "3.1.1"}`. 원본과 출력 SHA-256은 metrics.json에 있다. 이 모델은 용해도 예측 모델이며 TYK2 활성이나 독성 판정 모델이 아니다.

출처: 사용자 제공 교수님 코드와 CSV; 공개 데이터의 배포 경로는 [DeepChem Delaney CSV](https://github.com/deepchem/deepchem/blob/master/datasets/delaney-processed.csv). 학습에는 다운로드 대체본이 아닌 제공 CSV를 사용했다. scikit-learn 스킬의 재현·평가 기록 절차를 적용했으며 소프트웨어 스킬 출처는 Kassis et al. (2026), [Scientific Agent Skills](https://doi.org/10.48550/arXiv.2609.00065)다.

재현: 프로젝트 루트에서 `python experiment/solubility/run_solubility.py`.
