# ADMET-AI: 후보 14,322개 예측

**ADMET-AI 2.0.1**을 프로젝트 내부 `.venv`에 `pip install admet-ai`로 설치했다. 기존 reinvent4 환경의 Python 3.11 및 CUDA PyTorch를 읽기 전용으로 공유하는 system-site-packages venv이며, 추가 패키지는 이 venv에 설치했다. 기존 REINVENT 환경의 패키지는 제거하거나 변경하지 않았다. 버전과 설치 기록은 `installation_report.json`, `installation.log`, `parquet_installation_report.json`, `prediction_audit.json`에 있다.

## 입력·출력

- 입력: 금속·무기 제외 후 주 후보 **14,322개**, 기존 `model_smiles`.
- 동일 부모 구조는 한 번만 계산했다: **14,169개**를 추론한 뒤 153개 중복 기록을 원래 ChEMBL ID에 복원했다. 출력은 **14,322행**, 누락 0, 순서·ID 보존.
- GPU: NVIDIA GeForce RTX 4060, PyTorch 2.12.0+cu126, CUDA 12.6.
- 출력: **41개 학습 endpoint**(분류 31·회귀 10) + **11개 RDKit 물성** = **52개 값**, 각각에 대한 **DrugBank 백분위 52개**. 총 104개 ADMET 관련 숫자 열.
- 배치: 고유 구조 1,024개씩, 총 14개. 배치 추론·처리 합계 179.9초. 체크포인트와 배치 Parquet를 보존했다.
- **필터링·후보 삭제·점수 클리핑을 하지 않았다.** 혼합 MLP 주 점수와 WT 교차 확인 역할도 그대로 유지했다.

파일:

- `candidates_14322_admet.parquet`: 기존 후보의 모든 열 + ADMET 104열
- `admet_predictions.parquet`: 식별자·입력 SMILES + ADMET 104열
- `drugbank_percentiles.parquet`: 식별자 + 백분위 52열
- `endpoint_directions.md/.tsv/.json/.parquet`: **52개 endpoint 전부의 판정 방향**
- `drugbank_approved_reference.csv`: 설치 패키지의 승인 약물 참조 표 사본
- `endpoint_metadata_upstream.csv`: 설치 패키지의 endpoint·단위·출처·공개 성능 metadata 사본
- `prediction_audit.json`: 버전, 모델 10개 SHA-256, 참조 데이터 SHA-256, 행 수, 결측/범위 검증

## 양성 방향과 백분위

**[전체 endpoint 방향 표](endpoint_directions.md)**를 필터 설계 전에 확인한다. HIA/Bioavailability/PAMPA 양성은 흡수·투과 측면의 좋은 방향이다. hERG/AMES/DILI/ClinTox/발암성/피부 반응 양성은 위험 방향이다. CYP 억제와 기질은 별개이며 기질 양성에 고정된 좋음/유해 판정을 적용하지 않는다. BBB 투과도 목표에 따라 달라진다. **Lipinski는 위반 수가 아니라 충족 규칙 수**다. **LD50_Zhu는 log10(1/LD50[mol/kg])이므로 높을수록 더 독성인 방향**이다.

DrugBank 참조는 **2,845개 승인 약물**, ATC 필터 없음이다. 이 참조 수치는 ADMET 모델 예측값이며 해당 약물의 모든 endpoint가 실험으로 측정됐다는 뜻은 아니다. 라이브 DrugBank에서 최신 데이터를 별도 내려받은 것이 아니라 패키지에 포함된 고정 참조다.

백분위는 `scipy.stats.percentileofscore(..., kind='rank')`의 원점수 오름차순 값이다. **높은 백분위가 항상 좋다는 뜻이 아니다.** 유해 endpoint에서는 높은 백분위가 오히려 위험 방향이다. 일부 값은 부동소수점 연산으로 100.00000000000001이 되며 그대로 저장했다(범위 검증 허용 오차 1e-10). 향후 표시할 때 반올림할 수 있지만 원자료를 바꾸지는 않았다.

## 네트워크와 모델 가중치

설치와 CUDA 시험 예측은 성공했다. 가중치 10개(분류 앙상블 5개·회귀 앙상블 5개)와 DrugBank 참조는 배포 wheel에 포함돼 있었다. 이번 버전에서는 별도 가중치 서버에서 추가 다운로드할 필요가 없었다. 원본 API `ADMETModel(num_workers=0).predict()`를 사용했다.

## 결과 해석 제한

이번 14,322개에는 실측 endpoint 값이 없어 새 예측 MAE/AUC를 계산하지 않았다. metadata의 성능 숫자는 배포 모델 측의 공개 평가값이며 이번 후보 검증 성능이 아니다. 실측 독성이나 임상 안전성 확정으로 해석하지 않는다.

일부 회귀 출력이 metadata상 물리적 범위를 벗어난다. 원점수를 유지했고 별도 감사 기록으로 남겼다. 후속 필터에 그대로 넣기 전에 다음 항목을 확인해야 한다.

| endpoint | metadata 최소값 미만 | 최대값 초과 |
|---|---:|---:|
| PPBR_AZ | 45 | 1,244 |
| VDss_Lombardo | 2,832 | 0 |
| Half_Life_Obach | 1,174 | 0 |
| Clearance_Hepatocyte_AZ | 1,528 | 0 |
| Clearance_Microsome_AZ | 791 | 0 |

## 출처·재현

[공식 ADMET-AI 저장소](https://github.com/swansonk14/admet_ai), [공식 PyPI](https://pypi.org/project/admet-ai/2.0.1/), [TDC ADME 데이터 정의](https://tdcommons.ai/single_pred_tasks/adme/), [TDC 독성 데이터 정의](https://tdcommons.ai/single_pred_tasks/tox/). 실제 사용 버전은 설치 metadata 및 체크포인트 해시로 고정했다. 판정 방향의 프로젝트 해석은 endpoint 원래 정의와 구분해 표에 표시했다.

PowerShell에서 `.venv/Scripts/python.exe run_admet.py`로 기존 배치를 재사용할 수 있다. `python document_endpoints.py`로 방향 표를 재생성한다.
