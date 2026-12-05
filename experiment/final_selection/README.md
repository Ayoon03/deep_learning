# TYK2 JH2 최종 후보 확정 — 2026-12-05

**사용자 지시에 따라 용해도 P25 + ADMET 보통 + PAINS 제외 + 도킹 LE ≥ 0.30을 적용한 5개를 최종 계산 후보로 확정했다. A01·A07·A09·A10·B10이다. 엄격 ADMET의 4개는 민감도 분석이며 주 후보 목록을 대체하지 않는다.**

이 문서와 [selection_policy.json](selection_policy.json)이 최종 확정 상태의 기준이다. 이전 `final_candidates/` 20개는 두 갈래 검토 목록이며, `review/`와 `solubility_validation/`의 미확정·이전 −4 제안은 비교 기록으로 보존한다. “확정”은 이번 계산 프로젝트의 후보 목록 확정이다. 실험적 TYK2 결합·JH1 선택성·약효·안전성을 검증했다는 뜻은 아니다.

[보고서 화면](index.html) · [최종 5개 전체 CSV](final_candidates_5.csv) · [보고서용 핵심 값 CSV](final_candidates_5_report.csv) · [최종 5개 parquet](final_candidates_5.parquet) · [선정 정책](selection_policy.json)

## 최종 후보 5개

| 후보 | ID | affinity ↓ | CNNscore | CNNaffinity ↑ | LE | 집단 | 최대 Tanimoto | 교수님 logS |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| A01 | CHEMBL5876157 | -11.54699 | 0.8114 | 7.6918 | 0.3499 | both | 0.4605 | -4.0893 |
| A07 | CHEMBL5988346 | -11.07611 | 0.9266 | 8.0006 | 0.3077 | both | 0.4605 | -5.3019 |
| A09 | CHEMBL6037818 | -10.98238 | 0.8773 | 7.5721 | 0.3328 | both | 0.4471 | -3.4158 |
| A10 | CHEMBL5814056 | -10.95314 | 0.9458 | 7.9705 | 0.3129 | both | 0.4750 | -4.7794 |
| B10 | CHEMBL4991561 | -11.55223 | 0.8802 | 7.2559 | 0.3984 | activity_only | 0.3258 | -3.5866 |

각 행의 세 도킹 점수는 **같은 선정 포즈**의 값이다. 분자별 저장된 9개 포즈에서 CNNscore ≥ 0.80을 먼저 적용하고 그 안에서 affinity가 가장 낮은 포즈를 썼다. affinity 단위는 kcal/mol, CNNaffinity는 GNINA 예측 pK, LE는 −affinity/중원자 수(kcal/mol/중원자), logS는 교수님 모델의 log10(mol/L)이다. CNNscore는 포즈 신뢰도 경계로 사용했으며 최종 affinity 순위를 대신하지 않았다. 표 순서는 기존 후보 라벨 순서다.

**집단 표기 정정:** B10은 `activity_only`이며 `similarity_only`가 아니다. 최종 후보 중 `both`는 4개, `activity_only`는 1개, `similarity_only`는 0개다. B 갈래는 집단에 관계없이 최대 Tanimoto <0.4인 후보를 고르는 규칙이었다. B10이 유사도만으로 뽑힌 대조군인 것처럼 표시하지 않는다.

최대 Tanimoto는 기존 JH2 활성 447개에 대한 Morgan radius=2, 2,048 bits, chirality 포함 최대값이다. 모든 알려진 억제제·특허·문헌의 신규성 점수가 아니다. 같은 부모 구조의 ChEMBL 별칭은 `all_chembl_ids`, 최근접 활성 참조는 `nearest_JH2_bindingdb_monomer_ids`에 보존했다.

## 주요 ADMET 백분위

| 후보 | hERG ↓ | DILI ↓ | AMES ↓ | ClinTox ↓ | Caco-2 ↑ | HIA ↑ | 경구 생체이용률 ↑ | SR-ATAD5 ↓ |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| A01 | 75.84 | 80.61 | 62.08 | 91.35 | 21.17 | 46.30 | 70.76 | 79.60 |
| A07 | 86.43 | 97.44 | 63.98 | 95.46 | 26.29 | 49.59 | 76.15 | 96.08 |
| A09 | 65.34 | 86.62 | 57.19 | 88.17 | 20.16 | 42.92 | 82.63 | 70.84 |
| A10 | 70.73 | 91.16 | 45.56 | 86.12 | 24.47 | 50.37 | 96.51 | 73.63 |
| B10 | 51.18 | 92.13 | 93.68 | 66.19 | 24.93 | 54.75 | 91.35 | 70.80 |

참조는 동결된 승인 약물 목록 **2,579개**이고 점수는 ADMET-AI 2.0.1로 재추론한 동일 참조에 대한 백분위다. ↓는 낮을수록, ↑는 높을수록 선호한다. 백분위가 부작용 발생률 또는 실제 흡수율을 뜻하지 않는다. 원점수와 30개 전체 endpoint 백분위를 최종 CSV/parquet에 함께 저장했다.

최종 보통 정책은 **낮음 선호 ≤98.25513765025204**, **높음 선호 ≥1.7448623497479616**, 30개 방향성 항목 모두 만족이다. 기존 전체 라이브러리 분석의 부동소수점 경계 오차 허용치 `1e-10`을 그대로 적용했다. 새 생물학적 완화 폭을 더한 것은 아니다. 맥락 의존 BBB·혈장 단백 결합·분포용적·반감기 항목을 판정에 넣지 않았다.

[30개 endpoint별 보통·엄격 경계와 방향](ADMET_30_endpoint_boundaries.csv) · [5개 × 30항목 × 2단계 판정](final_5_ADMET_all_endpoint_decisions.csv)

## 엄격 단계 민감도 분석

- 보통 최종: **5개 — A01·A07·A09·A10·B10**.
- 엄격 민감도: **4개 — A01·A09·A10·B10**.
- 공통 4개, 보통 목록의 **80% 유지**, 1개(20%) 감소, 집합 Jaccard=**0.80**. 추가로 생기는 후보는 없다.
- 용해도 P25·PAINS·LE·원래 A/B 목록은 고정하고 ADMET만 보통에서 엄격으로 바꿨다.
- 엄격 경계는 낮음 선호 ≤95.26948429623884, 높음 선호 ≥4.7305157037611565다. 참조 1,291/2,579(50.06%)가 30항목을 공동 통과한다.

A07이 엄격 조건에서 제외되는 정확한 항목:

| 후보 | 항목 | 실제 백분위 | 보통 상한 | 엄격 상한 |
| --- | --- | --- | --- | --- |
| A07 | ClinTox | 95.463358 | 98.255138 | 95.269484 |
| A07 | DILI | 97.440869 | 98.255138 | 95.269484 |
| A07 | SR-ATAD5 | 96.083753 | 98.255138 | 95.269484 |

이 세 항목 모두 낮을수록 선호한다. A07의 교수님 logS −5.3019는 P25 경계 −5.4070 위이며 LE 0.3077도 0.30 이상이므로, 엄격 민감도에서 제외되는 사유는 ADMET이다. 엄격 조건까지 유지되는 4개를 상대적으로 기준 변화에 안정적인 부분집합으로 함께 보고한다. [민감도 4개 전체 값](sensitivity_strict_4.csv) · [탈락 endpoint 원자료](strict_sensitivity_failed_endpoints.csv)

## 두 기준의 75%는 각각의 참조 유지율

교수님 용해도 경계는 같은 저장 모델로 2,579개를 계산한 하위25분위 `logS ≥ -5.4070321554440035`다. 참조 1,935개(75.03%)를 유지하고 deucravacitinib과 TAK-279 모두 통과한다. ADMET 보통은 30항목 공동 통과가 1,940개(75.22%)가 되도록 기존에 보정했다. 두 정책의 목표 유지율을 75%로 맞췄지만 서로 다른 예측과 참조 탈락 집합을 사용하므로 **교집합 유지율이 75%가 되지는 않는다**.

| 조합 | 용해도 단독 통과 | ADMET 단독 통과 | 교집합 | 교집합 유지율 |
| --- | --- | --- | --- | --- |
| P25 + ADMET 보통 | 1935 | 1940 | 1633 | 63.32% |
| P25 + ADMET 엄격 | 1935 | 1291 | 1174 | 45.52% |

위 교집합은 용해도와 ADMET만 적용한 참조 계산이며 참조 약물에 PAINS·LE까지 적용한 값은 아니다. 독립 사건을 가정한 0.75²로 대체하지 않고 실제 참조 ID 교집합을 계산했다. ADMET 정책에 별도 모델의 Solubility_AqSolDB가 포함됨도 유지했으며 두 용해도 예측을 독립 검증으로 해석하지 않는다.

교수님 모델의 원래 −4 기준은 승인 참조 51.18%와 후보 5/20개만 통과시켰다. P25로 바꾸는 근거·두 약물 결과·전체 분포·참조 범위 민감도는 [용해도 검토 README](../solubility_validation/README.md)에 보존했다. 참조 중 351개는 학습 특징 범위를 벗어나고 246개는 여러 연결 성분을 포함한다. 참조 범위를 달리하면 P25 경계는 바뀌므로 A07까지 포함한 5개가 모든 보정 방식에 불변이라고 주장하지 않는다. 원래 요청된 동결 참조 전체를 주 기준으로 쓴다.

## 최종 깔때기: 모든 단계와 경계 근거

**단일 직선 필터가 아니다.** 주 후보와 유사도 대조군을 병렬로 뽑아 합쳤고, 도킹 이후 A/B 갈래를 다시 합쳐 20개를 검토했다. ID 수와 부모 구조 수를 명시한다. ADMET 전수 계산은 수행했지만 도킹 전에 ADMET으로 제외하지 않았으며 최종 ADMET 필터는 20개 검토 목록에서 적용했다. 원래 512개 샘플 실행은 전수 스크리닝의 깔때기 단계가 아니다. 스캐폴드별 대표 하나를 남기는 단계도 실행하지 않았다.

| 단계 | 남은 수 | 집계 단위 | 임계값 / 규칙 | 근거 및 한계 | 원자료 |
| --- | --- | --- | --- | --- | --- |
| ChEMBL 37 입력 | 2,897,819 | ChEMBL ID | 전체 chemreps; 헤더 제외 | ChEMBL 37 배포 자료 2,897,819행 확인 | [experiment/screen_full/counts_full.csv](../../experiment/screen_full/counts_full.csv) |
| 유효 구조 | 2,897,804 | ChEMBL ID | RDKit 파싱 성공 및 중원자 존재 | 계산 가능한 구조만 유지; 파싱 실패 15개 보존 | [experiment/screen_full/counts_full.csv](../../experiment/screen_full/counts_full.csv) |
| 원본 canonical 구조 중복 제거 | 2,897,639 | 고유 원본 구조 / 대표 ID | canonical isomeric SMILES 완전 일치 시 첫 행 | 입체화학을 보존한 정확 중복 제거; 165개 별칭 중복 | [experiment/screen_full/README.md](../../experiment/screen_full/README.md) |
| Ro5 통과 | 2,501,912 | 대표 ChEMBL ID | MW >500, cLogP >5, HBD >5, HBA >10 중 위반 ≤1 | Lipinski 경험칙의 네 경계; 위반 1개 허용은 기존 프로젝트 정책. 경구 효능 보장은 아님 | [experiment/screen_full/README.md](../../experiment/screen_full/README.md) |
| 활성·유사도·ADMET 전체 예측 | 2,501,912 | 대표 ChEMBL ID | 예측만 저장; 이 단계 ADMET 필터 없음 | 전체 분포·순서 비교를 위해 모두 계산; WT는 교차 확인용 | [experiment/admet_ai_full/completion_audit.json](../../experiment/admet_ai_full/completion_audit.json) |
| 주 후보: 혼합 MLP | 14,466 | ChEMBL ID | jh2_mixed_classifier_score ≥ 0.10 | 사용자가 확정한 탐색 폭. ≥0.10/0.05/0.01 골격 다양성 비교를 기록; 보정된 활성 확률이나 검증된 생물학적 경계 아님 | [experiment/activity_model/candidate_analysis/README.md](../../experiment/activity_model/candidate_analysis/README.md) |
| 주 후보: 금속·무기 제외 | 14,322 | ChEMBL ID | 원본에 금속 없음; 부모 구조 탄소 있음; 열거된 단순 무기 탄소 제외 | 사용자 요청 유기 후보 정의. 금속 반대이온도 제외; 규칙 목록과 144개 사유 보존 | [experiment/activity_model/candidate_analysis/preparation_audit.json](../../experiment/activity_model/candidate_analysis/preparation_audit.json) |
| 병렬 대조군: 유사도 상위 | 5,000 | ChEMBL ID | JH2 447개 기준 최대 Morgan Tanimoto 상위 5,000 | 사용자 지정 비교 집합 크기. 실현된 최저 유사도 약 0.364706은 순위 결과이며 별도 경계가 아님 | [experiment/docking_full/input_manifest.json](../../experiment/docking_full/input_manifest.json) |
| 주 후보·대조군 합집합 | 16,467 | ChEMBL ID | 합집합; 공통 ID 2,855개 한 번 | 14,322 + 5,000 − 2,855 = 16,467; 유사도 전용 추가 ID 2,145 | [experiment/docking_full/input_membership.parquet](../../experiment/docking_full/input_membership.parquet) |
| 도킹 부모 구조 중복 제거 | 16,279 | 고유 model_smiles 구조 | model_smiles 완전 일치; 명시 입체화학·전하 유지 | 추가 별칭 188개를 같은 구조 결과로 연결; 원본 canonical 중복 제거와 다른 단계 | [experiment/docking_full/docking_units.parquet](../../experiment/docking_full/docking_units.parquet) |
| 준비·도킹 성공 | 16,276 | 고유 구조 (16,464 ID) | 유효 새 3D 좌표 및 GNINA 결과 존재 | 3개 준비 실패는 별도 보존. 검증 수용체·22 Å 상자; CNN rescore/exhaustiveness16은 100개 속도시험으로 3일 이내 최고 정밀 조건 | [experiment/docking_full/completion_audit.json](../../experiment/docking_full/completion_audit.json) |
| 포즈 신뢰도 통과 | 7,932 | 고유 구조 (8,005 ID) | 9개 중 CNNscore ≥ 0.80인 포즈 ≥1; 그 중 affinity 최저 포즈 | 재도킹 RMSD 0.771 Å 정답 포즈 CNNscore 0.8034를 참조해 사용자가 0.80 승인. 단일 정답 사례로 전체 정확도를 보장하지 않음 | [experiment/final_candidates/selection_audit.json](../../experiment/final_candidates/selection_audit.json) |
| A 갈래: both 집단 | 1,884 | 고유 구조 | in_primary 및 in_similarity_control 모두 참 | 활성·유사도 두 선별법의 공통 집단; 독립 실험 검증은 아님 | [experiment/docking_analysis/selected_poses_0p8.parquet](../../experiment/docking_analysis/selected_poses_0p8.parquet) |
| B 갈래: 낮은 참조 유사도 | 6,322 | 고유 구조 | max_tanimoto_jh2_447 < 0.40 | 사용자가 지정한 신규성 탐색 경계; Morgan r2/2048/chirality 기준이며 특허·문헌 신규성 보장은 아님 | [experiment/final_candidates/selection_audit.json](../../experiment/final_candidates/selection_audit.json) |
| A 점수 우선 검토 목록 | 10 | 고유 구조 | affinity 오름차순 상위 10개 | 사용자 지정 후속 검토 규모. 절대 affinity 합격점은 만들지 않음 | [experiment/final_candidates/A_score_priority_top10.parquet](../../experiment/final_candidates/A_score_priority_top10.parquet) |
| B 신규성 우선 검토 목록 | 10 | 고유 구조 | affinity 오름차순 상위 10개 | 사용자 지정 후속 검토 규모. 집단 무관; activity_only도 포함 | [experiment/final_candidates/B_novelty_priority_top10.parquet](../../experiment/final_candidates/B_novelty_priority_top10.parquet) |
| 두 갈래 검토 목록 합집합 | 20 | 고유 구조 | 10 + 10; 선택 결과 중복 0 | A/B 후보 풀은 겹칠 수 있으나 실제 상위 10개 목록 간 중복 없음 | [experiment/final_candidates/all_20_candidates.parquet](../../experiment/final_candidates/all_20_candidates.parquet) |
| 용해도 P25 | 13 | 고유 구조 | 교수님 예측 logS ≥ -5.4070321554440035 | 같은 모델의 승인 참조 2,579개 하위25분위; 1,935개(75.03%) 유지. 두 기준 약물 통과; 사용자 최종 승인 | [experiment/solubility_validation/proposed_solubility_policy.json](../../experiment/solubility_validation/proposed_solubility_policy.json) |
| ADMET 보통 | 6 | 고유 구조 | 낮음 선호 백분위 ≤ 98.25513765025204; 높음 선호 ≥ 1.7448623497479616; 30항목 모두 | 승인 참조 1,940/2,579(75.22%)가 30항목을 공동 통과하도록 보정. 맥락 의존 항목 제외; 안전성 인증 아님 | [experiment/admet_ai_full/filter_policy.json](../../experiment/admet_ai_full/filter_policy.json) |
| PAINS 제외 | 5 | 고유 구조 | RDKit PAINS A+B+C 480개 패턴 일치 0 | Baell–Holloway 패턴 기반 간섭 경고; 사용자 제외 승인. 추가 제외 B03(catechol_A); 간섭 실측 확증은 아님 | [experiment/final_candidates/review/pains_matches.csv](../../experiment/final_candidates/review/pains_matches.csv) |
| 최종 후보 확정 | 5 | 고유 구조 | 도킹 LE = −affinity / 중원자 수 ≥ 0.30 | 사용자가 채택한 관례적 LE 기준으로 크기 편향을 보조 점검. 도킹 에너지 대리지표이며 TYK2 실험 임계값은 아님 | [experiment/final_selection/selection_policy.json](../../experiment/final_selection/selection_policy.json) |
| 민감도: ADMET 엄격 + PAINS + LE | 4 | 고유 구조 | ADMET 낮음 선호 ≤ 95.26948429623884; 높음 선호 ≥ 4.7305157037611565; PAINS 0; LE ≥0.30 | 승인 참조 1,291/2,579(50.06%) 공동 유지. 보통 최종 5개와 4개 공통; A07만 제외. 주 결론의 후보 수는 5개 | [experiment/final_selection/sensitivity_strict_4.csv](../../experiment/final_selection/sensitivity_strict_4.csv) |

[깔때기 CSV](final_funnel.csv) · [깔때기 parquet](final_funnel.parquet)

**근거 유형을 구분했다.** Ro5·PAINS·LE 지표의 문헌 근거, 용해도·ADMET의 참조 분포 보정, CNNscore의 재도킹 참조, 주 후보 크기·유사도·상위 N의 사용자 설계 선택이 섞여 있다. 혼합 점수 0.1·유사도 상위5,000·Tanimoto0.4·갈래별 상위10은 검증된 보편적 생물학적 절단값이 아니다. 이번 확정에서 추가 임의 경계나 새 점수 합산식은 만들지 않았고 기존 선택의 이유와 한계를 공개했다. 모든 값을 문헌·실험 검증 경계라고 소급해서 표현하지 않는다.

용해도 → ADMET → PAINS → LE 순서의 끝부분은 **20 → 13 → 6 → 5 → 5**다. 용해도에서 7개, ADMET에서 추가7개, PAINS에서 B03(catechol_A) 1개가 제외되고 LE에서 추가 제외는 없다. 원래20개에서 LE 단독 미달은 A03·A04·A08이지만 앞 단계에서 이미 탈락했다. 이는 LE가 필터에서 누락됐다는 뜻이 아니다. 최종5개는 원래A/B 상위20개 안의 결과이며 7,932개 전체를 새 정책으로 재탐색한 상위5개라고 부르지 않는다. [20개 전체 결정 행렬](decision_matrix_20.csv)

## 보고서용 구조와 포켓 그림

11pt 본문을 쓰는 A4 과제 보고서의 **본문 삽입 폭 160 mm**를 가정했다. 표제 11pt, 일반 설명 9–10pt, 원자 라벨9pt, 접촉 거리8.5pt이며 PNG는 원래 계산/벡터 좌표에서 **600 dpi로 직접 렌더링**했다. PNG 확대 보간으로 해상도를 늘리지 않았다. PDF는 실제 페이지 폭160mm이며 구조 SVG를 변환한 구조 PDF와 Matplotlib 포켓 PDF는 벡터다. 그림 크기를 더 줄이면 글자도 함께 줄어드므로 삽입 폭160mm를 유지한다.

- [5개 구조 모음 PNG](figures/final_5_structures_160mm.png) · [벡터 PDF](figures/final_5_structures_160mm.pdf) · [SVG](figures/final_5_structures_160mm.svg): **160 ×200mm**.
- [5쪽 포켓 그림 PDF](figures/final_5_pocket_contacts_160mm.pdf): 각 페이지 **160 ×170mm**. 각 후보별 PNG/PDF/SVG도 있다.
- [접촉 잔기 비교 PNG](figures/final_5_residue_contacts_160mm.png) · [PDF](figures/final_5_residue_contacts_160mm.pdf): **160 ×165mm**.
- [그림 캡션·삽입 안내](figure_captions.md) · [출력 크기·해시·버전 감사](figure_export_manifest.json).

포켓은 원래 선정 도킹 포즈 좌표와 도킹에 사용한 무수소 수용체 8S9A chain A로부터 리간드–단백질 **중원자 쌍 거리 ≤5Å**인 잔기를 모두 표시한다. 5Å는 이전에 사용자가 요청한 접촉 표시 범위이며 후보 필터가 아니다. 잔기별 최소 거리를 오른쪽에 모두 표시하고, 왼쪽에는 동일 포즈를 서로90도 다른 두 직교투영 시점으로 보여준다. 다섯 후보에 공통 카메라·공통 길이 범위·공통 거리 색상 범위를 사용했다.

주황 점선은 잔기별 최단 중원자 쌍이다. 각도·양성자화·전하를 검증한 수소결합·염다리·π 상호작용 분류가 아니므로 수소결합이라고 이름 붙이지 않았다. 회색 단백질·유색 리간드의 원래 좌표는 변형하지 않았다. [5Å 잔기별 거리](residue_contacts_5A.csv) · [모든 근접 원자 쌍](atom_pairs_5A.csv) · [히트맵 원자료](pocket_contact_heatmap_data.csv)

## 도킹 포즈 압축과 재현

- [최종5개 선정 포즈](poses/final_5_selected_poses.sdf.gz): **5레코드**, 최종 표에 사용한 포즈.
- [최종5개 전체9포즈](poses/final_5_all_45_poses.sdf.gz): **45레코드**, 포즈를 추가로 버리지 않았다.
- `poses/후보_ID_selected.sdf.gz`: 후보별 선정 포즈5개.
- [포즈 원본 위치·순위·점수·해시](pose_manifest.csv), [gzip 무손실 검증](pose_compression_audit.json).

원래 GNINA SDF 레코드 바이트·좌표·이름·세 점수를 그대로 압축했다. gzip의 시간 헤더를0으로 고정했으며 압축 해제 바이트와 SHA-256이 원본과 동일함을 확인했다. 원래20개 포즈도 부모 폴더의 `poses/*.sdf.gz`로 압축해 보존한다. 전체16,276개 도킹의9포즈146,484개는 이미 저장소의33개 샤드 `experiment/docking_full/shards/shard-*/poses.sdf.gz`에 보존돼 있다. 이번에 새 도킹이나 모델 학습을 수행하지 않았다.

프로젝트 루트에서 재현:

```powershell
.\experiment\admet_ai\.venv\Scripts\python.exe experiment/final_selection/finalize_results.py
.\experiment\admet_ai\.venv\Scripts\python.exe -m pip install --target experiment/final_selection/_vendor -r experiment/final_selection/figure_requirements.txt
.\experiment\admet_ai\.venv\Scripts\python.exe experiment/final_selection/make_report_figures.py
.\experiment\admet_ai\.venv\Scripts\python.exe experiment/final_selection/write_report.py
.\experiment\admet_ai\.venv\Scripts\python.exe experiment/final_selection/validate_final.py
```

실행 감사는 [finalization_audit.json](finalization_audit.json), 완성 파일 검증은 [validation.json](validation.json)에 있다. `_vendor/`의 설치 패키지와 브라우저 임시 프로필, 압축 전 로컬 SDF 사본은 Git에서 제외한다. 원자료·소스·필요 표·그림·gzip 포즈를 커밋 대상으로 한다.

## 근거 문헌과 원자료

- Lipinski et al. (1997), [Experimental and computational approaches to estimate solubility and permeability](https://doi.org/10.1016/S0169-409X%2896%2900423-1): Ro5 네 경험적 경계. 실제 구현과 위반≤1 정책은 [전수 물성 README](../screen_full/README.md).
- Hopkins, Groom & Alex (2004), [Ligand efficiency: a useful metric for lead selection](https://pubmed.ncbi.nlm.nih.gov/15109945/); Murray et al. (2014), [Validity of Ligand Efficiency Metrics](https://pmc.ncbi.nlm.nih.gov/articles/PMC4060940/). 이 보고서의 LE는 실험 결합에너지 대신 도킹 점수를 쓴 대리지표다. 0.30은 사용자가 채택한 관례적 참조값이며 이 타겟에서 검증된 실험 경계로 주장하지 않는다.
- Baell & Holloway (2010), [PAINS filters](https://pubs.acs.org/doi/abs/10.1021/jm901137j?journalCode=jmcmar). RDKit A+B+C480개 패턴 구현으로 재점검했다. 미검출은 실험 간섭 부재의 보증이 아니다.
- [기존 도킹 설정·성공/실패 기록](../docking_full/README.md), [CNNscore0.80 및 A/B 선정 감사](../final_candidates/selection_audit.json), [기존 ADMET 보정 정책](../admet_ai_full/filter_policy.json), [같은 모델 용해도 보정](../solubility_validation/README.md).
- Kassis, T., Agarwal, V., He, Y., Patel, D., & Brueckner, A. M. (2026), [Scientific Agent Skills](https://doi.org/10.48550/arXiv.2609.00065). RDKit·Matplotlib·scientific-visualization 작업 지침을 사용했다. 현재 arXiv 메타데이터에서 저자·연도·v2 갱신을 확인했다.
