<!-- candidate-analysis-update -->
최신 후보 분석: 혼합 MLP ≥ 0.1인 14,466개를 주 후보로 확정했다. WT는 보고용 교차 확인이며 독립 검증이 아니다. 금속·무기 제외, 3개 임계값 골격 다양성, 상위 20 골격, 점수–유사도와 회귀 6개 점수는 [candidate_analysis/README.md](candidate_analysis/README.md)에 있다. 아래 이전 기록의 미확정 임계값 표현은 과거 상태다.

# TYK2 활성 모델: 가상 스크리닝 검증과 보강

<!-- mixed-WT-user-policy -->
현재 사용자 선택: **혼합 MLP를 주 점수**, **WT MLP를 교차 확인용**으로 유지한다. 임계값은 아직 확정하지 않았다. 전체250만 개의 [임계값별 교차 집계·상관관계](score_agreement/README.md)와 `screening_policy.json`을 기준으로 한다. 이전 AUC만을 기준으로 한 WT 추천은 현재 사용 정책을 대체하지 않는다.
<!-- /mixed-WT-user-policy -->

<!-- model-state-review -->
모델 상태 재검토: [15개 저장 예측기의 실제 학습 건수·동일 혼합 집합 검증·약물 순위](model_review/README.md)를 확인했다. 447+5000 요청 집합의 최고는현재 혼합 MLP 전체 재학습본(AUC0.999995)이지만 학습양성447개가 모두 포함된다. 공통 독립 집합의 수치상 최고는WT 분류 MLP(AUC0.992649)이며 혼합 MLP는0.986618이다. 독립AUC 기준을 적용하면 이미저장된 `jh2_wt_classifier_score`를 주 점수로 사용할 수 있다. 차이의95% 구간은0을 포함한다. 아래 기존추천·분포의 주 점수는혼합 모델을 사용했던 당시 기록이다.
<!-- /model-state-review -->

<!-- full-ro5-summary -->
2026-11-30 추가 완료: Ro5 통과 **2,501,912개 전체**의 혼합/WT 분류 점수와 447개·2053개 참조 최대 Tanimoto를 계산했다. 점수 누락은 0개다. [전체 Parquet](full_ro5_screen/ro5_activity_scores.parquet), [분포 그림](full_ro5_screen/score_distributions.png), [실행·검증 기록](full_ro5_screen/README.md)을 참조한다. 이전 ‘전체 미실행’ 설명은 이 추가 실행 이전 상태다.
<!-- /full-ro5-summary -->

2026-11-30. 기존 모델과 활성끼리의 순위 평가를 보존하면서 무작위 ChEMBL 배경에 대한 평가, JH2 분류 모델 2종, JH1 회귀 모델 2종, WT 회귀·분류 모델을 추가했다. 모든 파일은 이 프로젝트 `experiment/activity_model/` 아래에 있다. 현재 통합 결과는 `metrics.json`, 새 파일은 `enhancement/`에 있다.

## 데이터 출처와 이전 결과 보존

활성 자료는 **BindingDB P29597 연결 TSV 스냅샷**이다. ChEMBL API가 DNS·HTTP 500 오류로 전체 활성 수집에 실패했고, `chembl_downloader.download_extract_sqlite(version='37')`도 공식 release/archived 두 경로에서 실패하여 사용자 지시에 따라 BindingDB로 바꾸었다. `collection.log`, `sqlite_download_status.json`, `bindingdb_download_manifest.json`에 오류·URL·수신 UTC·SHA-256을 기록했다. 원본 18개 TSV/4,447행, 정확한 양수 3,659개, 검열값 788개 제외라는 수집 이력은 유지했다. 최신 전체 BindingDB가 아니라 사전 생성된 연결 TSV의 스냅샷이라는 제한도 그대로다.

ChEMBL 37의 구조 자료는 기존 프로젝트 `chembl_37_id_smiles.txt` **2,897,819행**을 사용했다. 이번에는 새로 다운로드하지 않았다. 원본 SHA-256은 `dac8af44afb68c7fa7e84c055a6ffd485004850866023d31e81c26ef259420a7`이며 `enhancement/sampling_audit.json`에 경로와 추출 규칙을 기록했다.

기존 README 및 metrics는 [이전 README](enhancement/original_README.md), [이전 metrics](enhancement/original_metrics.json)에 원문 그대로 보관했다. 기존 JH2 회귀 체크포인트·CSV도 그대로 유지했고 해시를 확인했다. 이전 deucravacitinib/TAK-279의 ‘활성끼리 상위 몇 %’는 해당 활성 집합 내 상대 순위다. **활성/배경 분리 능력이나 전체 라이브러리에서의 enrichment를 측정하지 못하므로 가상 스크리닝 검증으로 대체 해석하지 않는다.** 그렇다고 새 AUC 평가가 실제 실험적 효능 검증을 대체하는 것도 아니다.

## 표본과 양성·음성 정의

고정 seed 20261130으로 ChEMBL 전체 행에서 균등한 무작위 인덱스를 중복 없이 뽑았다. 분자 정규화 후 알려진 BindingDB TYK2 분자·기준 약물과 동일한 연결성, 표본 간 중복, 유효하지 않은 구조를 제외했다. 염/전하는 정리하고, 중복 배제에는 동위원소·입체정보를 제외한 연결성을 썼다. 물성이나 모델 점수로 배경을 선별하지 않았다. 거절 내역은 sampling audit에 있다.

- 분류 개발용 배경 **4,500개**와 별도 외부 평가용 배경 **5,000개**는 분자 연결성 수준에서 서로 겹치지 않는다. 외부 평가 5,000개는 모델 학습에 사용하지 않았다.
- **무작위 분자를 비활성으로 가정했다.** 실제 비활성이 실험으로 확인된 데이터가 아니며, 알려지지 않은 TYK2 활성이 섞일 수 있다. 따라서 이 작업은 양성과 라벨 없는 배경을 비교하는 평가다.
- 사용자 요청에 따라 기존 JH2 **447개 모두를 양성**으로 썼다. 이 중 **39개는 pAffinity < 6**이다. 강력한 억제제 447개라고 해석하면 안 된다. 추후 효능 임계값을 정해 재평가할 여지가 있지만 이번 데이터 정의를 임의로 바꾸지 않았다.
- WT 자료는 명시적 V731I 측정값 150개를 제외한 **297분자**다. 남은 기록 중 변이 정보가 미기재인 자료도 있어 ‘모두 실험적으로 확인된 WT’라고 단정하지 않는다.
- 원래처럼 nM의 정확한 양수 값에 `pAffinity = 9-log10(value_nM)`를 적용하고, 동일 도메인·정규화 분자의 중앙값을 사용했다. 검열된 `<`, `>` 값은 사용하지 않았다.

## 평가 설계와 지표

모든 모델은 Morgan radius 2, 2048 bits(chirality 사용) + 기존 RDKit 물성 16개를 썼다. 스케일러는 학습 fold에만 적합했다. Bemis–Murcko scaffold를 분할 단위로 사용했으며 무작위 분자 분할은 하지 않았다. 기존 JH2 312/67/68(train/validation/test) 배정을 유지했다.

혼합 분류 데이터는 **447 + 4,500 = 4,947개**로 train 3,462(양성312), validation 742(양성67), test743(양성68)다. WT 분류 데이터는 같은 분할에서 변이체 양성만 제거해 **297 + 4,500 = 4,797개**가 됐다. WT train 3,390(양성240), validation709(양성34), test698(양성23)이며 양쪽의 배경 분할은 같다. scaffold가 학습/검증/평가에 걸친 경우는 0개다.

ROC-AUC, average precision, EF1%, EF5%를 기록했다. `EF = (상위 k개 중 양성 비율) / (전체 양성 비율)`이며 `k=ceil(fraction*N)`이다. 컷오프 동점은 입력 행 순서로 결정하지 않고 무작위 동점 해소 시 기대 양성 수로 계산했다. EF는 양성 비율에 따라 최대값이 달라지므로 **서로 다른 양성/배경 구성을 가진 표의 EF를 직접 비교하지 않는다.**

## 기존 두 회귀 모델: 447개 + 5,000개

요청한 5,447개 혼합 집합 결과다. **447개 중 일부가 기존 모델의 학습·검증에 사용됐으므로 이 표는 재대입이 포함된 진단 결과이며 독립적 성능 추정치가 아니다.**

| 평가 / 모델 | 양성 / 배경 | AUC | EF 1% | EF 5% |
|---|---:|---:|---:|---:|
| boosting | 447 / 5000 | 0.8828 | 12.19 | 12.19 |
| MLP | 447 / 5000 | 0.8029 | 6.87 | 9.51 |

독립 평가에서는 기존 test 활성 **68개**만 사용했다. 배경의 scaffold가 원래 train/validation 활성 scaffold와 겹치는지 검사했고, 이 경우는 없어 5,000개가 모두 남았다. 이 표를 기존 회귀 모델의 스크리닝 성능 판단에 사용한다.

| 평가 / 모델 | 양성 / 배경 | AUC | EF 1% | EF 5% |
|---|---:|---:|---:|---:|
| boosting | 68 / 5000 | 0.9269 | 62.84 | 14.08 |
| MLP | 68 / 5000 | 0.8709 | 14.61 | 14.08 |
| 학습 활성에 대한 최대 Tanimoto | 68 / 5000 | 0.9937 | 74.53 | 18.78 |

각 분자의 실제 점수는 `requested_447_plus_5000_scores.csv`, 독립 평가는 `strict_regression_screening_scores.csv`에 저장했다.

## 추가 분류 모델

HistGradientBoostingClassifier는 max_leaf_nodes 7/15 × max_iter 100/250 중 validation AUC로만 선택했다. learning_rate0.06, min_samples_leaf20, L2=1, class_weight=balanced, 내부 무작위 조기 종료는 끈 상태다. MLP는 2064→256→64→1, ReLU, dropout0.2, AdamW(0.001/weight_decay0.001), 양성 가중 BCE, batch128, validation AUC 조기 종료를 사용했다. 추가한 MLP들은 모두 **RTX 4060/CUDA**에서 실제 학습했으며 CPU fallback 없이 수행했다. CPU에서 학습한 부스팅과 GPU MLP의 장치 기록을 혼동하지 않도록 각 GPU audit에 별도 기록했다.

다음은 개발 데이터 내부의 독립 scaffold test 결과다.

| 평가 / 모델 | 양성 / 배경 | AUC | EF 1% | EF 5% |
|---|---:|---:|---:|---:|
| jh2_mixed_classifier / boosting | 68 / 675 | 0.9740 | 9.71 | 10.64 |
| jh2_mixed_classifier / MLP | 68 / 675 | 0.9857 | 10.93 | 10.64 |
| jh2_wt_classifier / boosting | 23 / 675 | 0.9830 | 26.01 | 15.61 |
| jh2_wt_classifier / MLP | 23 / 675 | 0.9784 | 26.01 | 17.34 |

분류 모델의 추가 외부 평가에서는 5,000개 배경 중 분류 train/validation 배경과 scaffold가 겹치는 547개를 제외해 **4,453개**를 사용했다. 정확한 분자가 중복된 것은 아니며, scaffold 일반화 평가를 위해 더 엄격하게 제외한 것이다. 혼합 MLP의 외부 AUC는 **0.9866**, EF1%는 **66.49**, EF5%는 **19.04**다(활성68/배경4453).

무작위 배경의 편향을 확인하려고 **물성 16개만 쓴 logistic regression 대조 모델**도 학습했다. 외부 AUC **0.9617**, EF1% **14.45**였다. 물성만으로도 높은 AUC가 나와, 이 배경 구성에서의 높은 AUC를 TYK2 특이적 결합 능력이나 새로운 골격 일반화의 증거로 과장하면 안 된다. 확인된 비활성·물성 대응 decoy·향후 실험 자료를 이용한 후속 검증이 필요하다.

## WT 전용과 혼합 모델의 공정한 비교

아래는 **동일한 WT test 23개 + 동일한 외부 배경 4,453개**에서 비교한 결과다. 변이체가 섞인 전체 68개 평가와 직접 비교하지 않았다.

| 평가 / 모델 | 양성 / 배경 | AUC | EF 1% | EF 5% |
|---|---:|---:|---:|---:|
| jh2_mixed_classifier_boosting | 23 / 4453 | 0.9877 | 77.84 | 17.38 |
| jh2_mixed_classifier_MLP | 23 / 4453 | 0.9605 | 86.49 | 17.38 |
| jh2_wt_classifier_boosting | 23 / 4453 | 0.9828 | 56.22 | 17.38 |
| jh2_wt_classifier_MLP | 23 / 4453 | 0.9813 | 86.49 | 17.38 |

동일 scaffold를 짝지어 500회 bootstrap한 WT−혼합 AUC 차이의 95% 구간은 부스팅 **[-0.0161, 0.0067]**, MLP **[-0.0002, 0.0625]**다. 둘 다 0을 포함하므로 이 작은 평가 자료로 WT 모델의 우위를 확정하지 않는다. MLP의 공통 WT EF1%/EF5%는 혼합과 WT가 같다.

WT 회귀 모델도 별도로 학습했다. 같은 WT 23개에서 기존 혼합 회귀와 비교하면 다음과 같다.

| 같은 WT 23개에서 비교 | MAE | R² | Spearman |
|---|---:|---:|---:|
| original_jh2_boosting | 1.1449 | 0.3217 | 0.7359 |
| original_jh2_MLP | 0.8255 | 0.4670 | 0.6794 |
| jh2_wt_regression_boosting | 1.2294 | 0.1906 | 0.6379 |
| jh2_wt_regression_MLP | 0.8415 | 0.4380 | 0.6669 |

## JH1 295개 및 WT 297개 회귀 모델

사용자가 300개 기준을 철회했으므로 JH1 295개로 학습했다. JH1은 train206/validation44/test45, WT는 기존 fold를 유지해 train240/validation34/test23이다. GradientBoostingRegressor와 GPU MLP를 각각 학습했다. 부스팅의 depth2/3 × estimators100/300, MLP의 epoch는 validation MAE로만 선택했다.

| 모델 | test 분자 | MAE | R² | Spearman |
|---|---:|---:|---:|---:|
| jh1_regression / boosting | 45 | 0.6365 | -0.3668 | 0.3281 |
| jh1_regression / MLP | 45 | 0.5319 | 0.0461 | 0.4730 |
| jh2_wt_regression / boosting | 23 | 1.2294 | 0.1906 | 0.6379 |
| jh2_wt_regression / MLP | 23 | 0.8415 | 0.4380 | 0.6669 |

JH1은 작은 자료이며 MLP test R²가 약 0.046으로 낮다. **JH2−JH1 예측 차이를 검증된 선택성으로 해석할 수 없다.** JH1과 JH2는 assay/endpoint 구성도 다르다. 작은 표본·단일 scaffold holdout·선택성 해석의 한계를 `metrics.json`에 명시했다.

## 스크리닝용 모델과 후보 유사도

기본 모델은 validation AUC로 선택한 **혼합 JH2 MLP**, WT MLP는 병행 점수로 둔다. WT가 통계적으로 우월하다는 근거가 부족하며, 혼합 모델의 추가 변이체 자료가 WT 회귀 평가에서 성능을 낮추지는 않았다. WT 생물학과의 일치 여부를 검토할 때 두 분류 점수가 크게 갈리는 후보를 별도 검토할 수 있다. 이 권고는 현 데이터의 탐색적 판단이며 확인된 최적 모델을 뜻하지 않는다.

검증용 체크포인트는 `enhancement/`에 보존했다. `enhancement/production/`에는 고정한 하이퍼파라미터·epoch로 **4,947개 전체**(WT는4,797개)를 다시 학습한 배포용 사본을 만들었다. MLP의 validation 선택 epoch는 두 모델 모두 1이었다. 전체 재학습 사본에는 독립 test가 남지 않으므로 위 성능 수치는 **검증용 사본의 결과**다. 분류 출력은 클래스 가중치를 쓴 양성/가정 배경 구분 점수이며 실제 활성 확률로 보정되지 않았다.

후보 442개에 대해 배포용 혼합/WT 분류 점수, 알려진 활성447개에 대한 최대 Morgan Tanimoto, 가장 가까운 BindingDB monomer ID를 계산했다. 결과는 [candidate_442_production_scores.csv](enhancement/candidate_442_production_scores.csv)다. 회귀·JH1 등 모든 검증용 모델 점수는 [candidate_442_scores.csv](enhancement/candidate_442_scores.csv)에 함께 있다.

**유사도는 모델의 출력값과 별도로 계산한 보조 지표지만 통계적으로 독립적인 증거는 아니다.** 모델과 동일한 Morgan 표현을 사용한다. 알려진 활성 자체를 447개 reference에 대조하면 자기 자신으로 유사도1이 되므로 이를 성능 증거로 사용하지 않았다. 위 독립 유사도 기준선은 학습 활성312개만 reference로 사용했다. 가까운 유사체도 활성이 급변할 수 있으며 유사도가 낮으면 새로운 골격에서의 예측을 더 신중하게 해석한다.

기준 약물의 **배포용** 점수도 별도로 확인했다.

| 기준 약물 | 혼합 분류 점수 | WT 분류 점수 | 최대 Tanimoto(447) |
|---|---:|---:|---:|
| deucravacitinib | 0.999930 | 0.999532 | 0.7183 |
| TAK-279 | 0.007602 | 0.011286 | 0.2727 |

TAK-279의 낮은 점수는 무작위 배경에 대한 높은 AUC에도 불구하고 알려진 새로운 JH2 억제제 골격을 놓칠 수 있음을 보여준다. 이 분자를 양성으로 추가하거나 검증 태그·분할을 바꿔 결과를 맞추지 않았다. 원래 두 기준 약물은 JH2 학습 데이터에 없었다.

## 실행과 파일

기존 후보442개는 실행을 완료했다. 전체2,897,819개 점수 계산은 이번에 실행하지 않았다. 아래 코드는 TSV/CSV/단일 TSV ZIP을 읽고, 원래 RDKit 환경에서 특징·유사도를 계산하며 별도 CUDA 프로세스에서 두 분류 점수를 계산한다. 기본 Python과 CUDA Python의 RDKit 버전이 달라 GPU 환경에서 특징을 다시 계산하지 않았다. chunk마다 진행 상태를 저장하고 같은 명령에 `--resume`을 붙이면 이어서 실행한다. 오류 구조는 행을 버리지 않고 status/error로 남긴다.

프로젝트 루트에서 전체 스크리닝:

```powershell
python experiment/activity_model/screen_activity.py --input chembl_37_id_smiles.zip --output experiment/activity_model/enhancement/chembl37_activity_scores.csv --workers 6 --chunk-size 2048 --resume
```

후보442개:

```powershell
python experiment/activity_model/screen_activity.py --input experiment/audit.csv --filter-status representative --output experiment/activity_model/enhancement/candidate_442_production_scores.csv --resume
```

재현 순서: `prepare_enhancement.py` → `train_enhancement.py` → `evaluate_enhancement.py` → `property_baseline.py` → `fit_screening_models.py` → `screen_activity.py`로 후보/기준약물 점수 → `verify_enhancement.py` → `report_enhancement.py`. 표본 CSV·분할 CSV·모델선택 기록·학습 이력·평가용 원시 점수·SHA-256을 저장했다. `jh1_regression_predictions.csv`와 `jh2_wt_regression_predictions.csv`에는 산점도용 observed/predicted/split이 있다.

검증에서 원래 모델 해시 불변, scaffold 누출0, 배경 연결성 중복0, EF 동점 처리, 실제 CUDA 추론과 독립 CPU checkpoint 재로딩의 일치, 완료된 작업의 resume 처리를 확인했다. 자세한 수치는 `enhancement/verification_audit.json`에 있다.

## 방법 근거

- [scikit-learn ROC-AUC](https://scikit-learn.org/stable/modules/generated/sklearn.metrics.roc_auc_score.html)
- [An Improved Metric and Benchmark for Assessing the Performance of Virtual Screening Models](https://pmc.ncbi.nlm.nih.gov/articles/PMC10980085/): 알려진 리간드·무작위 배경을 이용한 enrichment 평가의 해석을 다룬다.
- [Beware of Simple Methods for Structure-Based Virtual Screening: The Critical Importance of Broader Comparisons](https://pmc.ncbi.nlm.nih.gov/articles/PMC10015451/): 배경/decoy 선택 편향과 비교 기준의 중요성을 다룬다.
- [RDKit fingerprint API](https://www.rdkit.org/docs/source/rdkit.Chem.rdFingerprintGenerator.html)
