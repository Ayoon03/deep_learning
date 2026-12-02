# 모델 상태 및 동일 혼합 집합 검증

<!-- later-user-policy -->
후속 사용자 결정: 혼합 MLP 주 점수와 WT 교차 확인을 유지한다. 아래의 독립AUC 기준 WT 추천은 과거 조건부 비교이며 현재 선택이 아니다. [최신 교차 집계·상관관계](../score_agreement/README.md)를 참조한다.
<!-- /later-user-policy -->

2026-11-30. 저장된 예측 모델을 전수 확인하고 체크포인트에서 다시 추론했다. **주 모델14개 + 물성 대조1개 =15개**다. scaler는 별도 모델로 세지 않았다. 결과는 `model_inventory.json`, `validation_metrics.json`, `comparison_table.parquet`, `all_model_scores.parquet`에 있다. 재학습이나250만 재채점은 하지 않았다.

## 현재 사용 모델과 완료 여부

Ro5 통과 **2,501,912개**의 기존 주 점수는 **JH2 혼합 분류 MLP 전체 재학습본**, 보조 점수는 **JH2 WT 분류 MLP 전체 재학습본**이다. 사용한 체크포인트는 각각 아래 파일이다.

- `../enhancement/production/jh2_mixed_classifier_MLP.pt` → `jh2_mixed_classifier_score`
- `../enhancement/production/jh2_wt_classifier_MLP.pt` → `jh2_wt_classifier_score`

두 파일·스케일러의 SHA-256이 당시 full-screen checkpoint의 기록과 같은지 확인했다. 전체 Parquet의 SHA-256도 완료 기록과 일치한다. 부스팅, 회귀, JH1 모델은250만 개 주/WT 점수를 생성하는 데 사용하지 않았다.

요청한 **분류 모델(447+무작위 배경), JH1(295), WT(297)는 모두 완료**됐다. 회귀 모델은 scaffold 평가를 위해 학습 분할에만 적합했으며, ‘전체 자료295개’와 ‘실제 가중치 학습206개’를 구분해야 한다. 회귀 모델을 전체447/295/297개로 재학습한 별도 배포용 사본은 만들지 않았다. 분류 모델은 검증용과 전체 자료 재학습본을 각각 저장했다.

| 모델군 | 저장 알고리즘 | 자료 전체 | 실제 가중치 학습 | validation / test | 250만 채점 |
|---|---|---:|---|---|---|
| JH2 혼합 회귀 | 부스팅 + GPU MLP | 447 | 312 | 67 / 68 | 미사용 |
| JH1 회귀 | 부스팅 + GPU MLP | 295 | 206 | 44 / 45 | 미사용 |
| JH2 WT 회귀 | 부스팅 + GPU MLP | 297 | 240 | 34 / 23 | 미사용 |
| JH2 혼합 분류 · 검증용 | 부스팅 + GPU MLP | 4,947 | 312 양성 + 3150 가정 음성 = 3462 | 742 / 743 | 미사용 |
| JH2 WT 분류 · 검증용 | 부스팅 + GPU MLP | 4,797 | 240 양성 + 3150 가정 음성 = 3390 | 709 / 698 | 미사용 |
| JH2 혼합 분류 · 전체 재학습 | 부스팅 + GPU MLP | 4,947 | 447 양성 + 4500 가정 음성 = 4947 | 0 / 0 | MLP가 기존 주 점수 |
| JH2 WT 분류 · 전체 재학습 | 부스팅 + GPU MLP | 4,797 | 297 양성 + 4500 가정 음성 = 4797 | 0 / 0 | MLP가 기존 WT 보조 점수 |
| 물성만 사용하는 대조 모델 | LogisticRegression (물성16개) | 4,947 | 312 양성 + 3150 가정 음성 = 3462 | 742 / 743 | 미사용 |

분류 개발 자료 전체는 혼합 **447 양성 + 4500 가정 음성 =4947**, WT **297 양성 +4500 가정 음성 =4797**이다. validation/test의 혼합 분류 구성은 각각67/675,68/675(양성/배경), WT는34/675,23/675다. 회귀 자료는 BindingDB P29597의 정확한 Ki/Kd/IC50/EC50 값에서 도메인별 분자 pAffinity 중앙값을 계산한 것이다. WT는 명시적 V731I 변이체150개를 제외한 집합이며, 변이 미기재 기록도 포함한다. 특징은 Morgan radius2/2048bits + RDKit16개 물성이고, 물성 대조 모델만 Morgan을 사용하지 않는다.

## 요청한 447 활성 + 5000 무작위 ChEMBL

전에 확보해 둔 **동일한 평가용 ChEMBL5000개**를 재사용했다. 분류 학습용 배경4500개와 구조가 겹치지 않는다. 다른 모델마다 배경을 새로 뽑지 않았다. 이5447개에 대해15개 모델을 저장된 가중치로 다시 추론했다.

deucravacitinib은 이447개에 없고 평가 배경에서도 제외돼 있다. 따라서 **AUC/EF는5447개로 계산**하고, 약물은 순위 확인에만1개 추가해 **5448개 중 등수**를 계산했다. 높은 점수가1등이며, 동률이면 최소~최대 등수를 표시한다. deucravacitinib은15개 모델의 실제 학습 구조 어디에도 포함되지 않았다.

| 모델 | AUC | EF 1% | EF 5% | deucravacitinib 등수 / 5,448 | 447개 중 학습 포함 |
|---|---:|---:|---:|---:|---:|
| JH2 혼합 회귀 / boosting | 0.882760 | 12.186 | 12.186 | 222 | 312 |
| JH2 혼합 회귀 / MLP | 0.802932 | 6.868 | 9.508 | 263 | 312 |
| JH1 회귀 / boosting | 0.832219 | 6.868 | 4.285 | 1127 | 0 |
| JH1 회귀 / MLP | 0.786506 | 0.000 | 1.205 | 1946 | 0 |
| JH2 WT 회귀 / boosting | 0.858995 | 12.186 | 9.909 | 259 | 240 |
| JH2 WT 회귀 / MLP | 0.780453 | 7.090 | 7.945 | 335 | 240 |
| JH2 혼합 분류 · 검증용 / boosting | 0.996581 | 12.186 | 12.186 | 409 | 312 |
| JH2 혼합 분류 · 검증용 / MLP | 0.997841 | 12.186 | 12.186 | 402 | 312 |
| JH2 WT 분류 · 검증용 / boosting | 0.991869 | 12.186 | 12.186 | 335 | 240 |
| JH2 WT 분류 · 검증용 / MLP | 0.997641 | 12.186 | 12.186 | 286 | 240 |
| JH2 혼합 분류 · 전체 재학습 / boosting | 0.999988 | 12.186 | 12.186 | 179 | 447 |
| JH2 혼합 분류 · 전체 재학습 / MLP | 0.999995 | 12.186 | 12.186 | 195 | 447 |
| JH2 WT 분류 · 전체 재학습 / boosting | 0.999590 | 12.186 | 12.186 | 200 | 297 |
| JH2 WT 분류 · 전체 재학습 / MLP | 0.999711 | 12.186 | 12.186 | 205 | 297 |
| 물성만 사용하는 대조 모델 / logistic_regression | 0.958265 | 5.539 | 7.320 | 388 | 312 |

EF1%는상위55개, EF5%는상위273개이며 컷오프 동률은 무작위 동점 해소의 기대 양성 수를 사용했다. 이 양성 비율에서 가능한 EF 최대값은5447/447=**12.185682**다.

**요청한5447개에서 최고 AUC는 현재 사용한 혼합 분류 MLP 전체 재학습본의 0.999995078**다. deucravacitinib은 **195 / 5448등**이며 점수는 **0.999929905**다. 따라서 이 표의 단순 최대값과 현재 모델은 같다.

그러나 이 모델은 양성447개 전부를 이미 학습했다. 검증용 모델도312개 또는240개를 학습했다. **이 표는 학습 데이터 중복 정도가 서로 다르므로, 이 AUC만으로 가장 일반화가 좋은 모델을 선택할 수 없다.** 특히 전체 재학습본의 높은 AUC를 독립 검증 결과라고 보고하면 안 된다.

JH1 모델의 이 표 값은 JH2 양성 라벨에 JH1 예측을 대조한 진단값이다. 높은 JH1 예측은 JH1 결합 가능성을 뜻하므로 JH2 선택성 모델의 우수성 근거가 아니다. JH1 자체의 scaffold test45개에서 MLP R²는약0.046이고 부스팅은음수였으므로 선택성 판단의 불확실성도 유지된다.

## 동일한 독립 집합으로 모델 선택

검증용 JH2 모델8개의 학습·validation scaffold 합집합을 제외했다. 기존 test 활성 **68개**와 무작위 배경 **4453개**, 총4521개가 모두에게 공통으로 남았다. 양성68개에는 WT/변이 미기재23개와 변이체45개가 포함된다. 별도 전체 재학습본은 이 양성들을 학습했으므로 여기서 독립 평가 모델로 넣지 않았다. JH1은 목표 도메인이 달라 후보 선정에서 제외했다.

| 공통 독립 평가 모델 | AUC | EF 1% | EF 5% |
|---|---:|---:|---:|
| JH2 WT 분류 · 검증용 / MLP | 0.992649 | 60.704 | 19.038 |
| JH2 혼합 분류 · 검증용 / MLP | 0.986618 | 66.485 | 19.038 |
| JH2 WT 분류 · 검증용 / boosting | 0.983678 | 47.696 | 17.573 |
| JH2 혼합 분류 · 검증용 / boosting | 0.976333 | 66.485 | 17.573 |
| JH2 혼합 회귀 / boosting | 0.927557 | 62.149 | 14.059 |
| JH2 WT 회귀 / boosting | 0.888562 | 18.789 | 12.887 |
| JH2 혼합 회귀 / MLP | 0.868965 | 14.453 | 13.766 |
| JH2 WT 회귀 / MLP | 0.815901 | 7.227 | 9.079 |

**공통 독립 집합에서 수치상 최고는 WT 분류 MLP(AUC 0.992649)**이며, 현재 주 모델 계열의 혼합 분류 MLP(AUC0.986618)와 다르다. 독립 AUC 최대 모델을 쓰겠다는 기준을 적용한다면 전체 결과의 **`jh2_wt_classifier_score` 컬럼을 주 점수로 사용**하면 된다. WT 전체 재학습본으로 이미250만 개를 채점했으므로 재계산할 필요는 없다. 기존 파일·모델 설정·점수 컬럼을 임의로 덮어쓰지는 않았다.

짝지은 scaffold bootstrap500회의 WT−혼합 AUC 차이95% 구간은 **[-0.001182, 0.018157]**로0을 포함한다. 따라서 ‘수치상 최고’와 ‘통계적으로 입증된 우위’를 구분한다. 이 비교에 test 결과를 이용한 모델 선택 자체도 사후 비교이며, 새로운 독립 검증이 추가된 것은 아니다.

현재 또는새 기본 점수의 권장 정보를 기계적으로 읽을 때는 `validation_metrics.json`의 `decision.current_primary_score_column`과 `decision.recommended_score_column_by_common_independent_AUC`를 구분한다. full-screen 파일의 기존 주 점수는혼합, 이검토의 독립AUC 기준 권장 열은WT다.

## 검증 범위와 파일

- 15개 저장 예측기를 모두 목록에 포함했는지 실제 `.pt`/`.joblib` 파일과 대조했다.
- 기존 특징 캐시의25개 구조를 독립 재계산해 행 순서·특징 일치를 확인했다.
- 약물의 등수와 AUC/EF에서 쓰인 분모를 분리했다. 약물을 AUC에 끼워넣지 않았다.
- 250만 채점에 사용한 가중치·스케일러·최종Parquet의 해시를 대조했다.
- `all_model_scores.parquet`는5448행으로 cohort/label/common-holdout표시와15개 모델 점수를 담는다. 약물 행의label은1이지만 AUC 집계에서는 제외한다.
- `model_inventory.json`에는 모델별 경로, SHA-256, 자료 전체/실제학습/validation/test건수, 학습 중복 여부가 있다.

무작위 ChEMBL은 실험으로 확인된 비활성이 아니다. 모델 출력은 보정된 실제 활성 확률이 아니며, 기존 TAK-279의 낮은 점수와 데이터 출처·변이체·어세이 혼합의 한계도 유지된다. 이전 ‘활성끼리의 순위’ 결과는 삭제하지 않았다.

재현:

```powershell
python experiment/activity_model/review_model_state.py
python experiment/activity_model/write_model_review.py
```

<!-- git-backup-generated:start -->
## GitHub에서 제외한 파일 재생성

아래 명령은 **프로젝트 루트의 PowerShell**에서 실행한다. 각 파일은 표시된 명령으로 재생성된다. 선행 입력·환경·새 clone의 체크포인트 처리 방법은 루트 `README.md`를 먼저 확인한다. 원본 파일은 로컬에서 삭제하지 않았다. SHA-256은 루트 `backup_audit/excluded_files.csv`에 기록한다.

| 파일 | 바이트 | 재생성 명령 | 조건 |
|---|---:|---|---|
| `JH1_regression_MLP_scaled.npy` | 44978816 | `python experiment/activity_model/review_model_state.py` | 먼저 prepare_enhancement.py와 evaluate_enhancement.py 실행; GPU Python 경로 확인. |
| `JH2_WT_classifier_eval_MLP_scaled.npy` | 44978816 | `python experiment/activity_model/review_model_state.py` | 먼저 prepare_enhancement.py와 evaluate_enhancement.py 실행; GPU Python 경로 확인. |
| `JH2_WT_classifier_production_MLP_scaled.npy` | 44978816 | `python experiment/activity_model/review_model_state.py` | 먼저 prepare_enhancement.py와 evaluate_enhancement.py 실행; GPU Python 경로 확인. |
| `JH2_WT_regression_MLP_scaled.npy` | 44978816 | `python experiment/activity_model/review_model_state.py` | 먼저 prepare_enhancement.py와 evaluate_enhancement.py 실행; GPU Python 경로 확인. |
| `JH2_mixed_classifier_eval_MLP_scaled.npy` | 44978816 | `python experiment/activity_model/review_model_state.py` | 먼저 prepare_enhancement.py와 evaluate_enhancement.py 실행; GPU Python 경로 확인. |
| `JH2_mixed_classifier_production_MLP_scaled.npy` | 44978816 | `python experiment/activity_model/review_model_state.py` | 먼저 prepare_enhancement.py와 evaluate_enhancement.py 실행; GPU Python 경로 확인. |
| `JH2_mixed_regression_MLP_scaled.npy` | 44978816 | `python experiment/activity_model/review_model_state.py` | 먼저 prepare_enhancement.py와 evaluate_enhancement.py 실행; GPU Python 경로 확인. |
<!-- git-backup-generated:end -->
