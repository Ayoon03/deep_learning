# 재도킹 전 예측 모델 준비

주 후보 **14,322개 전부**에 용해도와 ADMET 예측을 추가했다. 이번 단계의 **필터링은 0건**이며 모든 ID·SMILES·기존 점수 열을 유지했다. REINVENT는 설치/파일 준비 점검만 수행했다.

통합 결과: **[candidates_14322_all_predictions.parquet](candidates_14322_all_predictions.parquet)** — 14,322행, 137열. 기존 후보 열에 **105열**을 추가했다(교수님 logS 1 + ADMET 52 + DrugBank 백분위 52). 결측·비유한 예측값은 0개다.

| 작업 | 버전/출처 | 입력 | 출력 | 방향 및 결과 |
|---|---|---|---|---|
| 용해도 | 사용자 제공 predict.py; sklearn 1.9.1 | Delaney 1,128개 학습 자료·후보 14,322개 | pred_logS | 높을수록 잘 녹음. 골격 heldout MAE **0.700406**, 기준 0.70 대비 **+0.000406**; 두 자리 반올림 0.70 |
| ADMET-AI | 2.0.1; 공식 패키지의 사전학습 모델 | 후보의 model_smiles | 41 예측 endpoint + 11 계산 물성, 각각 백분위 | 모든 endpoint의 방향이 같지 않음; [전체 52개 방향 표](admet_ai/endpoint_directions.md) 참조 |
| REINVENT | 4.8.24; MolecularAI | 설치 환경·공식 metadata·prior 파일 | 점검 JSON·prior 사본 | 생성 모델이며 고정 양성 방향 없음. CUDA 인식·의존성 검사 통과; 생성/학습 미실행 |

## 세부 보고서

- [용해도 README](solubility/README.md): 교수님 원본 코드의 학습 AST를 그대로 실행했다. 학습 1,025·heldout 103개는 원래 GroupShuffleSplit 결과다. test_size=0.2는 분자 수가 아닌 **골격 그룹 수**에 대한 비율이다. 외부 평가 집합의 골격 겹침은 0이다. 원본 코드와 데이터는 수정하지 않았다.
- [ADMET-AI README](admet_ai/README.md): GPU 전체 예측 완료. 승인 약물 2,845개의 패키지 참조 분포로 백분위를 계산했다. **백분위는 원점수의 크기 순서이며 안전성/좋음 순위가 아니다.** 가중치 10개가 wheel에 포함되어 추가 모델 서버 다운로드는 필요하지 않았다.
- [REINVENT README](reinvent4_check/README.md): NVIDIA GeForce RTX 4060 인식. 새 prior 다운로드는 DNS 실패로 완료되지 않았으나 **기존 23,528,840-byte PubChem prior를 확보했고 이번 세션의 공식 Zenodo metadata MD5와 일치**한다. 실제 파일 레코드는 20701824다. prior 역직렬화·샘플링·학습은 실행하지 않았다.

ADMET 일부 회귀값은 음의 반감기/청소율 또는 0~100% 밖 PPBR처럼 metadata상 물리 범위를 벗어난다. 원값을 보존하고 개수를 ADMET README와 감사 JSON에 기록했다. 이번에 임의로 잘라내거나 필터에 적용하지 않았다.

상세 파일: `solubility/metrics.json`, `admet_ai/prediction_audit.json`, `admet_ai/endpoint_directions.tsv`, `reinvent4_check/installation_audit.json`, `prediction_models_audit.json`. 각 README에 출처·버전·입출력·해석 방향을 기록했다.

재현 순서: `python experiment/solubility/run_solubility.py` → ADMET 가상환경 Python으로 `experiment/admet_ai/run_admet.py` → `python experiment/admet_ai/document_endpoints.py` → `python experiment/assemble_model_predictions.py`. REINVENT 네트워크 점검은 `python experiment/reinvent4_check/check_installation.py`로 별도 실행하며 분자 생성은 하지 않는다.
