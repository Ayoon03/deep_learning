---
name: screening-report
description: TYK2 JH2 가상 스크리닝 기말 보고서를 작성하거나 결과를 감사할 때 사용한다. experiment/의 실측 파일만 읽어 후보 축소 과정과 근거를 재현하고 report/에 저장한다.
---

모든 수치는 아래 지정한 파일에서 직접 읽는다. 기억, 추정, 반올림한 기억값으로 숫자를 쓰지 않는다. 파일에 없는 값은 보고서에 쓰지 않는다.

## 0. 자료를 어디서 읽는가

이 지침의 모든 경로는 저장소 루트 기준 상대경로다. 읽는 방법은 둘 중 하나를 쓴다.

1. **로컬에 저장소가 있으면** 그 경로에서 바로 읽는다.
2. **없으면** 아래 주소 뒤에 상대경로를 붙여 내려받아 읽는다.

```
https://raw.githubusercontent.com/Ayoon03/deep_learning/main/
```

예: `experiment/final_selection/final_candidates_5.csv` →
`https://raw.githubusercontent.com/Ayoon03/deep_learning/main/experiment/final_selection/final_candidates_5.csv`

저장소는 공개이므로 인증이 필요 없다. 1절이 참조하는 자료 파일은 모두 20KB 미만이고 4절의 그림 7개는 합쳐 약 1.5MB다. 그림은 바이트를 내려받아 임시 파일로 저장한 뒤 문서에 넣는다.

어느 쪽으로 읽었는지를 보고서 생성 로그에 한 줄 남긴다.

## 1. 먼저 검산한다

다음을 읽고 기대값과 맞는지 확인한 뒤, 확인 결과를 한 줄씩 출력하고 시작한다.

| 파일 | 읽을 값 | 기대값 |
|---|---|---|
| `experiment/screen_full/counts_full.csv` | 입력 행 수 | 2,897,819 |
| `experiment/final_selection/final_funnel.csv` | 단계 수, 마지막 단계 n | 21단계, 5 |
| `experiment/final_selection/final_candidates_5.csv` | 행 수, `candidate_label` | 5행, A01 A07 A09 A10 B10 |
| `experiment/redocking/all_pose_metrics.tsv` | `8S9A_A_receptor.pdb`의 rank 1 `RMSD_A` | 0.771 |
| `experiment/admet_ai_full/funnel_comparison.json` | `final_overlap`, `Jaccard` | 두 순서의 최종 집합 동일 |
| `experiment/reinvent4_expansion/final_filter/expansion_funnel.csv` | 첫 단계와 마지막 단계 분자 수 | 20,000 → 568 |
| `experiment/report_figures/sources.csv` | 기재된 그림 파일명 | 아래 4절의 6개가 모두 있을 것 |

하나라도 읽히지 않거나 값이 다르면 **보고서를 만들지 말고**, 어긋난 파일명과 읽은 값·기대값을 출력하고 멈춘다.

## 2. 중단 조건

다음 중 하나라도 해당하면 보고서를 생성하지 않고 이유를 출력한다.

- 1절 검산이 불일치한다
- 근거 파일이 전처리나 예제뿐이고 실제 예측 결과가 없다
- 그림 파일을 로컬에서도 0절의 주소에서도 가져오지 못한다
- 쓰려는 수치의 출처 파일을 지목할 수 없다

## 3. 보고서 구성과 쪽 배분

전체 **12쪽 이내**를 목표로 한다. 20쪽을 넘기면 안 된다. 괄호는 목표 쪽수다.

12쪽을 넘으면 아래 순서로 줄인다. 수치나 한계를 지우는 방식으로 줄이지 않는다.

1. 표 1(21단계 깔때기)에서 `집계 단위` 열을 뺀다.
2. 2절의 포켓 주변 잔기 24개 목록을 각주나 표 아래 한 줄로 내린다.
3. 3.2와 3.5를 각각 세 줄 이내로 줄인다.

1. **요약** (0.5) — 타겟, 출발 수, 최종 후보 수, 확장 결과를 각각 한 문장.
2. **질환과 타겟** (1.5) — 판상 건선, 인간 TYK2 JH2 알로스테릭 포켓. 근거는 `experiment/target.md`에서 읽는다. 구조는 PDB 8S9A chain A, 공결정 리간드 ZSB. 비항암 타겟을 고른 이유를 한 문단.
3. **모델 선정 근거** (3) — 아래 6계열을 각각 이름·버전·입력·출력·단위·판정 기준으로 적는다. 계산 제약을 어떻게 반영했는지를 **실측 수치로** 적는다(4절 FIG-05, 6절).
4. **후보를 좁힌 과정** (3) — FIG-01을 싣고, 21단계 전체는 `experiment/report_figures/funnel_full_stages.csv`를 표로 옮긴다. 각 단계마다 임계값과 제외 수를 적는다.
5. **최종 후보 구조** (2) — 5개의 ID, 구조, affinity, CNNscore, CNNaffinity, LE, 최대 Tanimoto, logS를 `final_candidates_5.csv`에서 읽어 표로. FIG-07을 싣는다.
6. **화학 공간 확장** (1.5) — REINVENT 4.8.24. `expansion_funnel.csv`의 단계별 분자 수와 골격 수를 표로. FIG-06을 싣는다.
7. **한계** (0.5) — 7절의 항목을 빠짐없이 적는다.

## 4. 그림

아래 6개만 쓴다. 다른 그림을 추가하지 않는다. 모두 160mm 너비 300dpi이므로 원본 크기 그대로 넣는다.

| 번호 | 파일 (`experiment/report_figures/` 아래) | 넣을 절 |
|---|---|---|
| FIG-01 | `funnel.png` | 4 |
| FIG-02 | `ro5_distributions.png` | 4 |
| FIG-03 | `activity_model_performance.png` | 3 |
| FIG-04 | `roc_enrichment.png` | 3 |
| FIG-05 | `funnel_order_comparison.png` | 3 |
| FIG-06 | `generated_chemical_space.png` | 6 |
| FIG-07 | `experiment/final_selection/figures/final_5_structures_160mm.png` | 5 |

**그림 번호는 위 표의 번호가 아니라 보고서에 등장하는 순서대로 1부터 다시 매긴다.** 본문에서 그림을 가리킬 때도 그 번호를 쓴다. 저장 직전에 번호가 1, 2, 3… 순으로 나오는지 확인한다.

캡션은 그림마다 한 줄로 쓰고, 끝에 출처 상대경로를 붙인다. 출처는 `experiment/report_figures/sources.csv`에서 읽는다. **그림 내용을 눈으로 본 것처럼 묘사하지 않는다.** 그림이 무엇을 보여주는지는 이 지침과 sources.csv에 적힌 범위까지만 쓴다.

## 5. 숫자를 쓸 때의 규칙

- **평가 집합을 반드시 함께 적는다.** 같은 모델이라도 집합이 다르면 값이 다르다. 독립 평가는 미학습 활성 68개 + 배경 4,453개 = 4,521개다. `model_review/README.md`의 표는 활성 447개 + 배경 5,000개 = 5,447개로 **다른 집합**이다. 어느 쪽 숫자인지 밝히지 않은 문장은 쓰지 않는다.
- **EF는 이론 최대값과 함께 적는다.** 천장은 비율이 커질수록 **내려간다.** 곱하지 않는다. 전체 N개, 활성 A개, 상위 x에서 최대 EF는 `min(A, N·x) / (N·x) ÷ (A/N)`이다. 독립 평가(N=4,521, A=68)에서는 다음과 같다.

| 구간 | 상위 개수 | 최대 EF |
|---|---|---|
| 1% | 45 | **66.5** |
| 5% | 226 | **20.0** |

  EF 1% 66.5는 상위 1%가 모두 활성이라는 뜻으로 천장에 닿은 값이다. EF 5% 19.038은 천장 20.0의 95.2%다. 천장 대비 비율을 함께 적는다.
- 임계값은 유효숫자 3~4자리로 쓴다. 전체 자릿수가 필요하면 본문이 아니라 표 각주에 둔다.
- 도킹 점수, 활성 점수, ADMET 백분위는 **예측**이다. 실험 결합력이나 안전성으로 쓰지 않는다.
- 모델 두 개가 같은 학습 자료를 쓰면 둘의 일치를 독립 검증이라고 쓰지 않는다.

## 6. 계산 제약 관련 실측값

3절에 쓸 값이다. 출처 파일에서 읽어 확인한 뒤 쓴다.

- 깔때기 순서 비교 → `experiment/admet_ai_full/funnel_comparison.json`의 `level: normal` 항목. **값을 더하지 말고 그대로 쓴다.** `activity_first_total_estimated_seconds`(939.767)는 이미 `activity_first_ADMET_estimated_seconds`(160.194)를 포함한 합계다(779.573 + 160.194 = 939.767). 여기에 160.194를 다시 더하면 틀린다. 배수는 `ADMET_first_total_estimated_seconds ÷ activity_first_total_estimated_seconds` = 27,399.240 ÷ 939.767 = **29.2배**다. 이 값은 그림 `funnel_order_comparison.png`에 적힌 배수와 같아야 한다. 다르면 보고서를 멈추고 알린다. 최종 집합 일치는 `final_overlap`과 `Jaccard`로 적는다.
- 도킹 설정 비교: 설정 3종을 같은 분자 100개에 돌린 소요 시간 → `experiment/docking_full/benchmark/{none_e8,rescore_e8,rescore_e16}/host_timing.json`의 `gnina_seconds`. 100으로 나눠 분자당 시간을 쓴다. CNN 재채점의 추가 비용은 `rescore_e8` ÷ `none_e8`로 계산한다. 채택한 설정은 `rescore_e16`(CNN 재채점, exhaustiveness 16, num_modes 9, seed 20261130)이며, 왜 더 비싼 쪽을 택했는지 적는다
- 재도킹 검증: 수용체 3종의 rank 1 RMSD → `experiment/redocking/all_pose_metrics.tsv`

## 7. 반드시 적을 한계

빠뜨리면 안 된다.

1. 최종 후보 5개 모두 DILI 백분위가 80을 넘는다(80.61 ~ 97.44). 값은 `final_candidates_5.csv`에서 읽는다.
2. 배포된 용해도 기준 logS ≥ −4는 승인 약물 deucravacitinib(−4.324)을 탈락시킨다. 승인 약물 2,579개의 P25인 −5.407로 교체했고, 그 근거는 `experiment/solubility_validation/`에 있다.
3. 확장 트랙에서 도킹 대상 1,000개를 활성 점수 상위로만 뽑아 골격 다양성이 5,707종에서 319종으로 좁아졌다. 탐색 범위를 말할 때는 생성 단계의 5,707종을 쓰고, 최종 통과 168종과 구분한다.
4. 도킹 점수를 생성 모델의 점수 함수에 넣지 않았으므로 확장 트랙에서 도킹 지표 개선은 기대 대상이 아니었고, 실제로 세 지표를 모두 넘은 분자는 없다.
5. 재도킹에서 수소를 추가한 수용체 2종은 rank 1 RMSD가 7.451 Å였다. 더 가까운 포즈(0.722 Å)는 2순위에 있었다. 탐색이 아니라 순위 매기기가 틀린 사례다.
6. 배경 분자는 미실험 화합물을 음성으로 가정한 것이며 실험으로 확인된 음성이 아니다.

## 8. 문체

- 한국어. 본문 **11pt 고정**.
- 한 문단은 네 문장 이내. 표와 그림으로 대체할 수 있으면 문장을 쓰지 않는다.
- 본문은 문단이든 글머리표 항목이든 모두 11pt로 쓴다. 성능 수치를 글머리표로 나열한 줄도 본문이다. 9pt는 표 안과 그림·표 캡션에만 쓴다.
- 다음 표현을 쓰지 않는다: 매우, 획기적인, 유망한 것으로 보인다, 향후 연구가 필요하다, 성공적으로, 주목할 만한.
- 결과를 평가하는 형용사 대신 수치와 비교 대상을 쓴다.
- 실패와 미달을 그대로 적는다. 낮은 점수를 다른 말로 바꾸지 않는다.

## 9. 저장

파일을 쓸 수 없는 환경이면 보고서 전문을 본문으로 출력하고, 각 그림이 들어갈 자리에 그림 번호와 파일 경로를 적는다. 그 경우에도 1절 검산과 5~8절 규칙은 그대로 지킨다.

파일을 쓸 수 있으면 `report/final.docx`에 python-docx로 저장한다. Normal 스타일의 글자 크기를 11pt로 지정하고 표와 캡션에도 같은 크기를 적용한다. 그림은 `Inches(6.3)` 너비로 삽입한다(160mm). 본문 11pt, 12쪽 이내.

저장한 뒤 다음을 다시 출력한다.

- 쪽수 (12쪽 이내인지)
- 그림 7개가 모두 들어갔는지, 번호가 1부터 순서대로인지
- 본문 글자 크기가 11pt인지
- 깔때기 순서 배수가 본문과 그림에서 같은지
- 보고서에 쓴 EF 값마다 천장이 함께 적혀 있는지
- 1절 검산 결과

문체나 구성을 고쳐야 하면 완성된 보고서를 직접 수정하지 않는다. 이 지침을 고치고 새 세션에서 다시 생성한다.
