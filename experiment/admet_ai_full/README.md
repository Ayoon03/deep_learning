# Ro5 전체 2,501,912개 ADMET-AI

완료 후 핵심 결과는 [결과 요약](RESULTS_SUMMARY.md)에 정리했다.

전체 예측과 병합 완료: **2,501,912 / 2,501,912행**. 실패로 표시한 행은 0개이며 제거하지 않았다. 입력 ID·순서 및 배치 해시를 대조했다.

이번 실행은 **ADMET만 수행하며 도킹은 실행하지 않는다.** 사용자가 도킹 선행 조건을 철회하고 GPU·CPU 전체 사용을 허용했다([execution_scope.json](execution_scope.json)). 이 기준은 **안전성 인증 기준이 아니라 깔때기 순서 비교용 기준**이다. 승인 약물과 비슷한 모델 예측 분포에 있다는 사실이 실제 안전성이나 임상 적합성을 보장하지 않는다.

## 데이터와 모델

입력은 `experiment/activity_model/full_ro5_screen/ro5_activity_scores.parquet`의 **2,501,912행 전부**다. 이전 Ro5 규칙은 위반 ≤1이고 중복 제거된 원본 통과 집합이다. 주 활성 점수는 기존 `jh2_mixed_classifier_score ≥ 0.1`로 고정한다. WT 점수는 교차 확인용으로 유지한다. 추가 구조 정규화 없이 기존 `model_smiles`를 입력한다.

ADMET-AI **2.0.1**, Chemprop **2.3.1**, PyTorch **2.12.0+cu126**, NVIDIA RTX 4060을 사용한다. 41개 학습 endpoint + 11개 RDKit 물성 = 52개 값과 각 값의 DrugBank 백분위 52개를 저장한다. 원점수를 클리핑하거나 실패한 분자를 삭제하지 않는다. 모델·입력·방향 표·참조 해시는 [input_manifest.json](input_manifest.json)에 있다.

## 정확히 2,579개인 승인 약물 참조

설치된 2.0.1의 기본 참조는 2,845개이므로 그대로 사용하지 않았다. 공식 저장소의 **v_1.3.1에 포함된 2,579개 약물 ID·SMILES 전체**를 받았다. 그중 현재 2.0.1 참조와 일치하는 ID는 2,552개, 정확히 같은 SMILES가 존재하는 행은 2,528개여서 단순히 2,845개에서 임의 추출하는 방식은 적절하지 않다.

이 2,579개를 **현재 후보와 동일한 ADMET-AI 2.0.1 모델로 재예측**하여 새 참조 표를 만들었다. 이전 버전의 모델 예측값을 현재 후보 예측값과 혼용하지 않았다. ID·SMILES·행 수·순서를 유지했고 52개 출력 결측은 0개다. 참조의 승인 상태는 원 배포본의 정의를 따르며 최신 규제 상태를 다시 조사한 목록은 아니다.

- [공식 2,579개 다운로드 원본](reference/drugbank_approved_v1_3_1.csv)
- [다운로드 URL·시각·SHA-256](reference/reference_download.json)
- [현재 모델로 다시 계산한 참조](reference/drugbank_2579_admet_2_0_1.csv)
- [참조 재계산 감사](reference/reference_reprediction_audit.json)

기존 `experiment/admet_ai/`의 14,322개 결과는 2,845개 참조를 사용했으므로, 이번 2,579개 기준의 백분위와 직접 같다고 보지 않는다. 기존 파일은 수정하지 않았다. `reference/drugbank_approved_reference.csv`는 기존 2,845개 참조 사본으로 출처 비교용이며 실제 필터 계산에는 쓰지 않는다.

## 백분위와 세 단계 보정

원점수의 오름차순 백분위는 `scipy.stats.percentileofscore(kind='rank')`와 같다. `numpy.searchsorted`로 동등하게 계산해 52개 항목의 반복 백분위 계산 비용을 줄였다. 동점·참조 밖 값·NaN 및 기존 14,322개 결과에서 정확성을 확인했다([percentile_equivalence_audit.json](percentile_equivalence_audit.json)). 해당 감사는 계산식의 동등성 검사이며 기존 2,845개 백분위를 새 기준으로 재사용했다는 뜻이 아니다.

기존 방향 표에서 방향이 명확한 **학습 endpoint 30개**를 선택했다. 낮음 선호이면 원점수 백분위 p를, 높음 선호이면 100−p를 불리한 방향의 백분위로 정의한다. 각 약물에서 30개 값의 최댓값을 구하고, 이 최댓값의 승인 약물 분포에서 사용자 지정 90%·75%·50% 분위 경계를 택한다. 따라서 **30개 항목을 모두 만족하는 승인 약물의 전체 통과율**을 보정한 것이다. 개별 항목에 각각 90·75·50백분위를 적용한 것이 아니다.

동점은 같은 판정으로 유지하고 경계를 포함하므로 실제 참조 보존율이 목표보다 조금 높다. 경계를 맞추려고 같은 점수의 약물을 ID로 나누거나 임의 제거하지 않았다.

| 단계 | 목표 참조 통과율 | 실제 참조 통과 | 낮음 선호 항목 백분위 | 높음 선호 항목 백분위 |
|---|---:|---:|---:|---:|
| 느슨 | 90% | 2,328 / 2,579 (90.27%) | ≤ 99.379604 | ≥ 0.620396 |
| 보통 | 75% | 1,940 / 2,579 (75.22%) | ≤ 98.255138 | ≥ 1.744862 |
| 엄격 | 50% | 1,291 / 2,579 (50.06%) | ≤ 95.269484 | ≥ 4.730516 |

BBB 투과, 혈장 단백 결합, 분포용적, 반감기, 청소율, CYP 기질 여부 등 맥락 의존 항목은 **저장만 한다**. BBB 투과를 좋은 방향으로 보상하지 않는다. RDKit 계산 물성도 이번 ADMET 필터에 추가하지 않는다. CYP/P-gp 억제와 Tox21 신호는 기존 표의 낮음 선호를 따르되, 모든 양성을 실제 생체 독성과 동일시하지 않는다. ADMET 실패 또는 비유한 출력은 통과 여부를 미확인으로 두고 별도 집계한다.

| 적용 endpoint | 방향 | 느슨 | 보통 | 엄격 |
|---|---|---:|---:|---:|
| `HIA_Hou` | 높음 선호 | ≥ 0.620396 | ≥ 1.744862 | ≥ 4.730516 |
| `Bioavailability_Ma` | 높음 선호 | ≥ 0.620396 | ≥ 1.744862 | ≥ 4.730516 |
| `Solubility_AqSolDB` | 높음 선호 | ≥ 0.620396 | ≥ 1.744862 | ≥ 4.730516 |
| `Caco2_Wang` | 높음 선호 | ≥ 0.620396 | ≥ 1.744862 | ≥ 4.730516 |
| `PAMPA_NCATS` | 높음 선호 | ≥ 0.620396 | ≥ 1.744862 | ≥ 4.730516 |
| `Pgp_Broccatelli` | 낮음 선호 | ≤ 99.379604 | ≤ 98.255138 | ≤ 95.269484 |
| `CYP1A2_Veith` | 낮음 선호 | ≤ 99.379604 | ≤ 98.255138 | ≤ 95.269484 |
| `CYP2C19_Veith` | 낮음 선호 | ≤ 99.379604 | ≤ 98.255138 | ≤ 95.269484 |
| `CYP2C9_Veith` | 낮음 선호 | ≤ 99.379604 | ≤ 98.255138 | ≤ 95.269484 |
| `CYP2D6_Veith` | 낮음 선호 | ≤ 99.379604 | ≤ 98.255138 | ≤ 95.269484 |
| `CYP3A4_Veith` | 낮음 선호 | ≤ 99.379604 | ≤ 98.255138 | ≤ 95.269484 |
| `hERG` | 낮음 선호 | ≤ 99.379604 | ≤ 98.255138 | ≤ 95.269484 |
| `ClinTox` | 낮음 선호 | ≤ 99.379604 | ≤ 98.255138 | ≤ 95.269484 |
| `AMES` | 낮음 선호 | ≤ 99.379604 | ≤ 98.255138 | ≤ 95.269484 |
| `DILI` | 낮음 선호 | ≤ 99.379604 | ≤ 98.255138 | ≤ 95.269484 |
| `Carcinogens_Lagunin` | 낮음 선호 | ≤ 99.379604 | ≤ 98.255138 | ≤ 95.269484 |
| `LD50_Zhu` | 낮음 선호 | ≤ 99.379604 | ≤ 98.255138 | ≤ 95.269484 |
| `Skin_Reaction` | 낮음 선호 | ≤ 99.379604 | ≤ 98.255138 | ≤ 95.269484 |
| `NR-AR` | 낮음 선호 | ≤ 99.379604 | ≤ 98.255138 | ≤ 95.269484 |
| `NR-AR-LBD` | 낮음 선호 | ≤ 99.379604 | ≤ 98.255138 | ≤ 95.269484 |
| `NR-AhR` | 낮음 선호 | ≤ 99.379604 | ≤ 98.255138 | ≤ 95.269484 |
| `NR-Aromatase` | 낮음 선호 | ≤ 99.379604 | ≤ 98.255138 | ≤ 95.269484 |
| `NR-ER` | 낮음 선호 | ≤ 99.379604 | ≤ 98.255138 | ≤ 95.269484 |
| `NR-ER-LBD` | 낮음 선호 | ≤ 99.379604 | ≤ 98.255138 | ≤ 95.269484 |
| `NR-PPAR-gamma` | 낮음 선호 | ≤ 99.379604 | ≤ 98.255138 | ≤ 95.269484 |
| `SR-ARE` | 낮음 선호 | ≤ 99.379604 | ≤ 98.255138 | ≤ 95.269484 |
| `SR-ATAD5` | 낮음 선호 | ≤ 99.379604 | ≤ 98.255138 | ≤ 95.269484 |
| `SR-HSE` | 낮음 선호 | ≤ 99.379604 | ≤ 98.255138 | ≤ 95.269484 |
| `SR-MMP` | 낮음 선호 | ≤ 99.379604 | ≤ 98.255138 | ≤ 95.269484 |
| `SR-p53` | 낮음 선호 | ≤ 99.379604 | ≤ 98.255138 | ≤ 95.269484 |

기계 판독용 [endpoint_thresholds.tsv](endpoint_thresholds.tsv), [filter_policy.json](filter_policy.json), 원래 [전체 endpoint 방향 표](reference/endpoint_directions.md).

## 배치, 메모리, 재시작

저장 배치는 **50,000행**, 내부 추론은 **1,024행**이다. 원본 ID와 순서를 유지하며 내부 묶음 안의 동일 SMILES만 한 번 계산한 후 원래 행에 복원한다. 51개 저장 배치가 된다(마지막 1,912행).

모델은 CUDA를 필수로 사용한다. CPU affinity는 전체 28개 논리 CPU를 허용하고 PyTorch/BLAS는 현재 4스레드, DataLoader는 자식 프로세스 없이 실행한다. 모든 코어를 무조건 동시에 바쁘게 만드는 설정은 아니다. 작은 내부 배치와 단일 모델 프로세스를 사용해 메모리 복제를 막는다.

Windows 프로세스의 resident working set에 **3.5 GiB 상한**을 적용하고, 프로세스 트리 RSS를 0.25초마다 관측해 **4 GiB 배치 RAM 예산**을 확인한다. CUDA allocator 예산은 별도로 3 GiB다. 가상 주소/페이지 파일 크기와 물리 RAM RSS는 다른 지표다.

내부 1,024행도 atomic Parquet + 해시를 저장한다. 5만 행이 끝나면 배치 Parquet를 확정하고 `checkpoint.json`을 atomic 갱신한다. 중단 후에는 같은 입력·모델·코드 해시일 때 완료된 배치와 내부 묶음을 재사용한다. 모델/코드가 바뀌면 결과 혼합을 거부한다. OS 재부팅 뒤에는 아래 재시작 명령을 다시 실행한다.

첫 배치 뒤 오류 문자열 컬럼의 dtype만 고정하는 호환성 보완을 했다. 성공 행만 있는 배치와 오류 행이 있는 배치의 Parquet 문자열 타입이 달라지는 문제를 예방한 것이다. 수치 예측·백분위·첫 50,000행 파일과 SHA-256은 그대로 유지했다. 유일한 코드 차이와 체크포인트 서명 이력은 `schema_compatibility_migration.json`, 벤치마크 당시 코드는 `benchmark_code/`에 보존했다.

```powershell
& '.\experiment\admet_ai_full\launch.ps1' -Mode full
```

전체 예측 뒤 메모리에 전부 올리지 않고 단일 Parquet로 병합하고, **2,501,912행인지 대조**한다. 실패 행에는 `admet_status`와 `admet_error`가 남는다. 시스템/GPU 오류로 실행이 멈추면 `last_stop.json`에 기록하고 미완료 상태를 유지한다. 성공했다고 표시하지 않는다.

## 첫 5만 개 벤치마크

첫 50,000개 처리 시간은 **498.16초 (8.30분)**이다. 모델 준비 0.06초는 별도다. 첫 배치 기준 전체 예상은 **6.92시간**, 나머지 예상은 6.79시간이다. 첫 배치는 재사용한다. 관측 최대 프로세스 메모리는 1.367 GiB, CUDA allocator 최고 사용량은 50.0 MiB였다. 분자 크기와 PC 부하에 따라 예상은 달라진다.

벤치마크 예상 시간을 사용자에게 알린 뒤 나머지를 시작하도록 별도 실행 단계로 나누었다. CPU·GPU는 현재 ADMET 작업이 사용하며 도킹과 동시에 실행하지 않는다.

## 깔때기 비교

| 기준 | 순서 | 단계별 행 수 |
|---|---|---|
| 느슨 | 활성 → 유기 → ADMET | 2,501,912 → 14,466 → 14,322 → **11,355** |
| 느슨 | ADMET → 활성 → 유기 | 2,501,912 → 2,275,758 → 11,487 → **11,355** |
| 보통 | 활성 → 유기 → ADMET | 2,501,912 → 14,466 → 14,322 → **7,278** |
| 보통 | ADMET → 활성 → 유기 | 2,501,912 → 1,730,895 → 7,399 → **7,278** |
| 엄격 | 활성 → 유기 → ADMET | 2,501,912 → 14,466 → 14,322 → **3,304** |
| 엄격 | ADMET → 활성 → 유기 | 2,501,912 → 889,778 → 3,408 → **3,304** |

| 기준 | 두 경로 최종 공통 후보 | 최종 집합 일치율 |
|---|---:|---|
| 느슨 | 11,355 | 100% |
| 보통 | 7,278 | 100% |
| 엄격 | 3,304 | 100% |

[비교 표 TSV](funnel_comparison.tsv), [단계별 개수·시간 TSV](funnel_stage_counts_and_times.tsv), [비교 JSON](funnel_comparison.json).

활성 통과 14,466개와 기존 금속·무기 제외 후 14,322개를 구분한다. 비교에서는 기존 유기 후보 여부를 별도 단계로 표시한다. 같은 고정 활성·ADMET·유기 조건을 적용하므로 최종 집합은 순서와 관계없이 일치해야 한다. 실제 두 순서로 필터링하고 ID 집합을 대조한다. 단계별 계산량이 달라지는 것이 비교 목적이다.

시간 비교 파일도 생성하되 추정과 실측을 구분한다. 전체 ADMET 시간은 이번 실행 실측이고, 활성 먼저 경로의 ADMET 시간은 실제 내부 묶음 시간의 비례 배분 추정이다. 기존 활성 단계 시간은 주 모델뿐 아니라 WT·유사도까지 계산한 이전 전체 파이프라인 779.57초이며, ADMET 이후 일부만 계산하는 경우의 시간은 비례 추정이다. 이를 실제 두 경로를 모두 새로 실행한 시간으로 쓰면 안 된다. 유기 필터 시간·최종 병합·보고서 생성은 비교 합계에서 제외한다.

## 결과 파일

- `batches/part-*.parquet`: 5만 행 단위 결과, 배치별 JSON 해시·시간·메모리
- `inflight/part-*/chunk-*.parquet`: 더 세밀한 재시작용 내부 결과
- `admet_ai_ro5_all.parquet`: 완료 후 합친 전체 2,501,912행
- `checkpoint.json`, `progress.json`, `completion_audit.json`: 재시작·진행·완료 검증
- `decision_matrix.parquet`, `failed_molecules.parquet`: 세 단계 판정과 실패 행
- `funnel_comparison.tsv`, `funnel_stage_counts_and_times.tsv`, `funnel_comparison.json`: 비교 표
- `final_candidates_loose.parquet`, `final_candidates_normal.parquet`, `final_candidates_strict.parquet`: 최종 후보 ID 및 판정

아직 존재하지 않는 완료 파일은 전체 처리가 끝나면 생성된다. 원본 프로젝트 입력과 기존 14,322개 ADMET 파일은 보존한다.

출처: [ADMET-AI 공식 저장소](https://github.com/swansonk14/admet_ai), [공식 v_1.3.1 참조 CSV](https://raw.githubusercontent.com/swansonk14/admet_ai/v_1.3.1/admet_ai/resources/data/drugbank_approved.csv), [공식 웹 서비스의 2,579개 설명](https://admet.ai.greenstonebio.com/).

GPU 자원 관리와 스트리밍 작업에 참고한 스킬 출처: Kassis, T., Agarwal, V., He, Y., Patel, D., & Brueckner, A. M. (2026). *Scientific Agent Skills: A Library of Procedural Knowledge for Research Agents*. [arXiv:2609.00065](https://doi.org/10.48550/arXiv.2609.00065). 실제 계산 결과는 연결된 로컬 실행 기록에 근거한다.

<!-- git-backup-generated:start -->
## GitHub에서 제외한 파일 재생성

아래 명령은 **프로젝트 루트의 PowerShell**에서 실행한다. 각 파일은 표시된 명령으로 재생성된다. 선행 입력·환경·새 clone의 체크포인트 처리 방법은 루트 `README.md`를 먼저 확인한다. 원본 파일은 로컬에서 삭제하지 않았다. SHA-256은 루트 `backup_audit/excluded_files.csv`에 기록한다.

| 파일 | 바이트 | 재생성 명령 | 조건 |
|---|---:|---|---|
| `admet_ai_ro5_all.parquet` | 1196296804 | `& experiment/admet_ai/.venv/Scripts/python.exe experiment/admet_ai_full/prepare.py; & experiment/admet_ai/.venv/Scripts/python.exe experiment/admet_ai_full/run_full.py --resume-full; & experiment/admet_ai/.venv/Scripts/python.exe experiment/admet_ai_full/analyze_funnels.py` | Windows/CUDA, ro5_activity_scores.parquet 필요. 입력 manifest와 체크포인트를 새 실행용으로 분리. 기존 filter_policy.json 유지. 현재 배치 진행 상태와 무관하게 전체 재계산. |
| `decision_matrix.parquet` | 27752295 | `& experiment/admet_ai/.venv/Scripts/python.exe experiment/admet_ai_full/prepare.py; & experiment/admet_ai/.venv/Scripts/python.exe experiment/admet_ai_full/run_full.py --resume-full; & experiment/admet_ai/.venv/Scripts/python.exe experiment/admet_ai_full/analyze_funnels.py` | Windows/CUDA, ro5_activity_scores.parquet 필요. 입력 manifest와 체크포인트를 새 실행용으로 분리. 기존 filter_policy.json 유지. 현재 배치 진행 상태와 무관하게 전체 재계산. |
<!-- git-backup-generated:end -->
