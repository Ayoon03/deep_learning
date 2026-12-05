"""Write the authoritative final-selection report from saved audited results."""
from pathlib import Path
import json,html
import pandas as pd

B=Path(__file__).resolve().parent
C=pd.read_parquet(B/'final_candidates_5.parquet')
FUNNEL=pd.read_parquet(B/'final_funnel.parquet')
POLICY=json.loads((B/'selection_policy.json').read_text(encoding='utf-8'))
FAIL=pd.read_parquet(B/'strict_sensitivity_failed_endpoints.parquet')
JOINT=pd.read_parquet(B/'reference_joint_retention.parquet')
MATRIX=pd.read_parquet(B/'decision_matrix_20.parquet')
CONTACTS=pd.read_parquet(B/'residue_contacts_5A.parquet')

def md(headers,rows):
    return '\n'.join(['| '+' | '.join(headers)+' |','| '+' | '.join(['---']*len(headers))+' |']+
        ['| '+' | '.join(str(x).replace('|','/') for x in row)+' |' for row in rows])

score_headers=['후보','ID','affinity ↓','CNNscore','CNNaffinity ↑','LE','집단','최대 Tanimoto','교수님 logS']
score_rows=[[r.candidate_label,r.chembl_id,f'{r.affinity:.5f}',f'{r.CNNscore:.4f}',f'{r.CNNaffinity:.4f}',f'{r.ligand_efficiency_docking:.4f}',r.membership_group,f'{r.max_tanimoto_jh2_447:.4f}',f'{r.professor_pred_logS_recomputed:.4f}'] for r in C.itertuples()]
epnames=['hERG','DILI','AMES','ClinTox','Caco2_Wang','HIA_Hou','Bioavailability_Ma','SR-ATAD5']
epheaders=['후보','hERG ↓','DILI ↓','AMES ↓','ClinTox ↓','Caco-2 ↑','HIA ↑','경구 생체이용률 ↑','SR-ATAD5 ↓']
eprows=[[r['candidate_label']]+[f"{r[e+'_drugbank_approved_percentile']:.2f}" for e in epnames] for r in C.to_dict('records')]
funnel_headers=['단계','남은 수','집계 단위','임계값 / 규칙','근거 및 한계','원자료']
funnel_rows=[[r.stage,f'{r.n:,}',r.count_unit,r.threshold,r.basis_and_limit,f'[{r.source}]({"../../"+r.source})'] for r in FUNNEL.itertuples()]
funnel_table=md(funnel_headers,funnel_rows)
fail_table=md(['후보','항목','실제 백분위','보통 상한','엄격 상한'],[
    [r.candidate_label,r.endpoint,f'{r.drugbank_percentile:.6f}','98.255138',f'{r.threshold_percentile:.6f}'] for r in FAIL.itertuples()])
remaining=MATRIX[MATRIX.final_selection_confirmed]
joint_table=md(['조합','용해도 단독 통과','ADMET 단독 통과','교집합','교집합 유지율'],[
    ['P25 + ADMET '+('보통' if r.ADMET_level=='normal' else '엄격'),r.solubility_P25_pass_n,r.ADMET_pass_n,r.joint_solubility_ADMET_n,f'{r.joint_percent:.2f}%'] for r in JOINT.itertuples()])
readme=f'''# TYK2 JH2 최종 후보 확정 — 2026-12-05

**사용자 지시에 따라 용해도 P25 + ADMET 보통 + PAINS 제외 + 도킹 LE ≥ 0.30을 적용한 5개를 최종 계산 후보로 확정했다. A01·A07·A09·A10·B10이다. 엄격 ADMET의 4개는 민감도 분석이며 주 후보 목록을 대체하지 않는다.**

이 문서와 [selection_policy.json](selection_policy.json)이 최종 확정 상태의 기준이다. 이전 `final_candidates/` 20개는 두 갈래 검토 목록이며, `review/`와 `solubility_validation/`의 미확정·이전 −4 제안은 비교 기록으로 보존한다. “확정”은 이번 계산 프로젝트의 후보 목록 확정이다. 실험적 TYK2 결합·JH1 선택성·약효·안전성을 검증했다는 뜻은 아니다.

[보고서 화면](index.html) · [최종 5개 전체 CSV](final_candidates_5.csv) · [보고서용 핵심 값 CSV](final_candidates_5_report.csv) · [최종 5개 parquet](final_candidates_5.parquet) · [선정 정책](selection_policy.json)

## 최종 후보 5개

{md(score_headers,score_rows)}

각 행의 세 도킹 점수는 **같은 선정 포즈**의 값이다. 분자별 저장된 9개 포즈에서 CNNscore ≥ 0.80을 먼저 적용하고 그 안에서 affinity가 가장 낮은 포즈를 썼다. affinity 단위는 kcal/mol, CNNaffinity는 GNINA 예측 pK, LE는 −affinity/중원자 수(kcal/mol/중원자), logS는 교수님 모델의 log10(mol/L)이다. CNNscore는 포즈 신뢰도 경계로 사용했으며 최종 affinity 순위를 대신하지 않았다. 표 순서는 기존 후보 라벨 순서다.

**집단 표기 정정:** B10은 `activity_only`이며 `similarity_only`가 아니다. 최종 후보 중 `both`는 4개, `activity_only`는 1개, `similarity_only`는 0개다. B 갈래는 집단에 관계없이 최대 Tanimoto <0.4인 후보를 고르는 규칙이었다. B10이 유사도만으로 뽑힌 대조군인 것처럼 표시하지 않는다.

최대 Tanimoto는 기존 JH2 활성 447개에 대한 Morgan radius=2, 2,048 bits, chirality 포함 최대값이다. 모든 알려진 억제제·특허·문헌의 신규성 점수가 아니다. 같은 부모 구조의 ChEMBL 별칭은 `all_chembl_ids`, 최근접 활성 참조는 `nearest_JH2_bindingdb_monomer_ids`에 보존했다.

## 주요 ADMET 백분위

{md(epheaders,eprows)}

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

{fail_table}

이 세 항목 모두 낮을수록 선호한다. A07의 교수님 logS −5.3019는 P25 경계 −5.4070 위이며 LE 0.3077도 0.30 이상이므로, 엄격 민감도에서 제외되는 사유는 ADMET이다. 엄격 조건까지 유지되는 4개를 상대적으로 기준 변화에 안정적인 부분집합으로 함께 보고한다. [민감도 4개 전체 값](sensitivity_strict_4.csv) · [탈락 endpoint 원자료](strict_sensitivity_failed_endpoints.csv)

## 두 기준의 75%는 각각의 참조 유지율

교수님 용해도 경계는 같은 저장 모델로 2,579개를 계산한 하위25분위 `logS ≥ {POLICY['solubility_logS_threshold']!r}`다. 참조 1,935개(75.03%)를 유지하고 deucravacitinib과 TAK-279 모두 통과한다. ADMET 보통은 30항목 공동 통과가 1,940개(75.22%)가 되도록 기존에 보정했다. 두 정책의 목표 유지율을 75%로 맞췄지만 서로 다른 예측과 참조 탈락 집합을 사용하므로 **교집합 유지율이 75%가 되지는 않는다**.

{joint_table}

위 교집합은 용해도와 ADMET만 적용한 참조 계산이며 참조 약물에 PAINS·LE까지 적용한 값은 아니다. 독립 사건을 가정한 0.75²로 대체하지 않고 실제 참조 ID 교집합을 계산했다. ADMET 정책에 별도 모델의 Solubility_AqSolDB가 포함됨도 유지했으며 두 용해도 예측을 독립 검증으로 해석하지 않는다.

교수님 모델의 원래 −4 기준은 승인 참조 51.18%와 후보 5/20개만 통과시켰다. P25로 바꾸는 근거·두 약물 결과·전체 분포·참조 범위 민감도는 [용해도 검토 README](../solubility_validation/README.md)에 보존했다. 참조 중 351개는 학습 특징 범위를 벗어나고 246개는 여러 연결 성분을 포함한다. 참조 범위를 달리하면 P25 경계는 바뀌므로 A07까지 포함한 5개가 모든 보정 방식에 불변이라고 주장하지 않는다. 원래 요청된 동결 참조 전체를 주 기준으로 쓴다.

## 최종 깔때기: 모든 단계와 경계 근거

**단일 직선 필터가 아니다.** 주 후보와 유사도 대조군을 병렬로 뽑아 합쳤고, 도킹 이후 A/B 갈래를 다시 합쳐 20개를 검토했다. ID 수와 부모 구조 수를 명시한다. ADMET 전수 계산은 수행했지만 도킹 전에 ADMET으로 제외하지 않았으며 최종 ADMET 필터는 20개 검토 목록에서 적용했다. 원래 512개 샘플 실행은 전수 스크리닝의 깔때기 단계가 아니다. 스캐폴드별 대표 하나를 남기는 단계도 실행하지 않았다.

{funnel_table}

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
.\\experiment\\admet_ai\\.venv\\Scripts\\python.exe experiment/final_selection/finalize_results.py
.\\experiment\\admet_ai\\.venv\\Scripts\\python.exe -m pip install --target experiment/final_selection/_vendor -r experiment/final_selection/figure_requirements.txt
.\\experiment\\admet_ai\\.venv\\Scripts\\python.exe experiment/final_selection/make_report_figures.py
.\\experiment\\admet_ai\\.venv\\Scripts\\python.exe experiment/final_selection/write_report.py
.\\experiment\\admet_ai\\.venv\\Scripts\\python.exe experiment/final_selection/validate_final.py
```

실행 감사는 [finalization_audit.json](finalization_audit.json), 완성 파일 검증은 [validation.json](validation.json)에 있다. `_vendor/`의 설치 패키지와 브라우저 임시 프로필, 압축 전 로컬 SDF 사본은 Git에서 제외한다. 원자료·소스·필요 표·그림·gzip 포즈를 커밋 대상으로 한다.

## 근거 문헌과 원자료

- Lipinski et al. (1997), [Experimental and computational approaches to estimate solubility and permeability](https://doi.org/10.1016/S0169-409X%2896%2900423-1): Ro5 네 경험적 경계. 실제 구현과 위반≤1 정책은 [전수 물성 README](../screen_full/README.md).
- Hopkins, Groom & Alex (2004), [Ligand efficiency: a useful metric for lead selection](https://pubmed.ncbi.nlm.nih.gov/15109945/); Murray et al. (2014), [Validity of Ligand Efficiency Metrics](https://pmc.ncbi.nlm.nih.gov/articles/PMC4060940/). 이 보고서의 LE는 실험 결합에너지 대신 도킹 점수를 쓴 대리지표다. 0.30은 사용자가 채택한 관례적 참조값이며 이 타겟에서 검증된 실험 경계로 주장하지 않는다.
- Baell & Holloway (2010), [PAINS filters](https://pubs.acs.org/doi/abs/10.1021/jm901137j?journalCode=jmcmar). RDKit A+B+C480개 패턴 구현으로 재점검했다. 미검출은 실험 간섭 부재의 보증이 아니다.
- [기존 도킹 설정·성공/실패 기록](../docking_full/README.md), [CNNscore0.80 및 A/B 선정 감사](../final_candidates/selection_audit.json), [기존 ADMET 보정 정책](../admet_ai_full/filter_policy.json), [같은 모델 용해도 보정](../solubility_validation/README.md).
- Kassis, T., Agarwal, V., He, Y., Patel, D., & Brueckner, A. M. (2026), [Scientific Agent Skills](https://doi.org/10.48550/arXiv.2609.00065). RDKit·Matplotlib·scientific-visualization 작업 지침을 사용했다. 현재 arXiv 메타데이터에서 저자·연도·v2 갱신을 확인했다.
'''
(B/'README.md').write_text(readme,encoding='utf-8')
(B/'final_funnel.md').write_text('# 최종 깔때기\n\n'+funnel_table+'\n\nID/고유 구조 단위를 구분하고 병렬 A/B 경로를 단일 직선 탈락으로 합치지 않는다. 근거의 성격과 한계는 README에 설명했다.\n',encoding='utf-8')
captions=['# 11pt 보고서 삽입 안내 및 캡션','',
'본문 폭 160 mm를 가정했다. 이미지 너비를160mm로 지정하고 비율을 고정한다. 그림 캡션은 본문 편집기에서11pt로 넣는다. 구조 원자 라벨9pt·일반 설명9–10pt·표제11pt는 이 삽입 크기 기준이다. PDF 또는 SVG를 우선 사용하고, 편집기가 지원하지 않으면600dpi PNG를 사용한다.','',
'**그림 1. TYK2 JH2 최종 계산 후보 5개의 구조.** 용해도 P25(동일 교수님 모델의 승인 참조75% 유지), ADMET 보통(승인 참조의30개 방향성 항목 공동75% 유지), PAINS 미검출, 도킹 LE≥0.30을 모두 충족한 후보이다. A01·A07·A09·A10은 both 집단이고 B10은 activity_only 집단이다. 라벨은 원래20개 검토 목록과 동일하다. 구조는 model_smiles의 연결성·명시 입체화학을 유지한2차원 도식이며 실측 활성을 의미하지 않는다.','']
cards=[]
for r in C.itertuples():
    n=int((CONTACTS.candidate_label==r.candidate_label).sum())
    stem=f'{r.candidate_label}_{r.chembl_id}_pocket_160mm'
    captions += [f'**그림 {r.candidate_label}. {r.chembl_id}의 TYK2 JH2 포켓 내 도킹 포즈 및 근접 잔기.** 8S9A chain A의 저장된9포즈 중 CNNscore≥0.80을 충족하는 최소 affinity 포즈이다. 리간드–단백질 중원자 거리≤5Å인 {n}개 잔기를 모두 표시했다. 왼쪽은 원래 좌표의 서로90도 다른 직교투영 시점, 오른쪽은 각 잔기의 최단 중원자 거리이다. 주황 점선은 기하학적 근접을 나타내며 수소결합 종류를 지정한 것이 아니다. affinity={r.affinity:.3f} kcal/mol, CNNscore={r.CNNscore:.3f}, CNNaffinity={r.CNNaffinity:.3f}.',
        f'[PNG](figures/{stem}.png) · [PDF](figures/{stem}.pdf) · [SVG](figures/{stem}.svg)','']
    cards.append(f'<article><h3>{r.candidate_label} · {r.chembl_id}</h3><p>{r.membership_group} · 5 Å 이내 {n}개 잔기</p><img src="figures/{stem}.png" alt="{r.chembl_id} 저장 포즈의 두 직교투영과 {n}개 근접 잔기 거리"><p><a href="figures/{stem}.pdf">160 mm 벡터 PDF</a> · <a href="poses/{r.candidate_label}_{r.chembl_id}_selected.sdf.gz">선정 포즈 gzip</a></p></article>')
captions += ['**그림 7. 최종5개 후보의 포켓 근접 잔기 비교.** 각 셀은 리간드와 해당 잔기 사이의 최소 중원자 거리(Å)다. 모든 후보에 공통2–5Å 색 범위를 적용했다. 회색은5Å 이내 원자 쌍이 없음을 뜻하며 거리0을 뜻하지 않는다. 원래 좌표에서 계산한 기하학적 접촉이며 상호작용 종류나 기여 에너지를 나타내지 않는다.']
(B/'figure_captions.md').write_text('\n'.join(captions),encoding='utf-8')
def ht(headers,rows):
    return '<div class="scroll"><table><thead><tr>'+''.join('<th>'+html.escape(str(x))+'</th>' for x in headers)+'</tr></thead><tbody>'+''.join('<tr>'+''.join('<td>'+html.escape(str(x))+'</td>' for x in row)+'</tr>' for row in rows)+'</tbody></table></div>'
page='''<!doctype html><html lang="ko"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>TYK2 JH2 최종 확정 후보 5개</title><style>
body{font-family:system-ui,"Malgun Gothic",sans-serif;background:#f3f6f8;color:#192c3b;margin:0}main{max-width:1400px;margin:auto;padding:30px}h1{font-size:28px}h2{margin-top:32px}.note{background:#e0f0eb;border-left:5px solid #00836b;padding:16px}p{line-height:1.75}.scroll{overflow-x:auto;margin:18px 0}table{border-collapse:collapse;background:white;width:100%;font-size:14px}th,td{padding:10px;text-align:left;border-bottom:1px solid #d4dfe5}th{background:#dfeaf0;white-space:nowrap}a{color:#006692}img{width:100%;height:auto;background:white}.structures{max-width:850px;display:block;margin:auto}.cards{display:grid;grid-template-columns:repeat(2,minmax(300px,1fr));gap:24px}article{background:white;padding:16px}.funnel table{min-width:1150px}.funnel td{vertical-align:top}small{color:#536672}@media(max-width:750px){.cards{grid-template-columns:1fr}main{padding:15px}}@media print{body{background:white}main{padding:0}.cards{display:block}article{break-inside:avoid}img{max-width:160mm}}</style><main>
<h1>TYK2 JH2 · 최종 후보 5개 확정</h1><p>2026-12-05 · 인간 TYK2 JH2 · 판상 건선 연구 · 사용자 승인 정책</p>
<p class="note"><b>A01 · A07 · A09 · A10 · B10</b><br>용해도 P25 + ADMET 보통 + PAINS 제외 + LE ≥ 0.30. 엄격 ADMET의4개는 민감도 분석입니다. 최종 계산 후보 확정이며 실험적 약효·선택성·안전성 확인을 뜻하지 않습니다.</p>
<p><a href="README.md">근거·한계 전체 보고서</a> · <a href="final_candidates_5.csv">최종 전체 값 CSV</a> · <a href="final_funnel.csv">깔때기 CSV</a> · <a href="figure_captions.md">그림 삽입 크기·캡션</a> · <a href="poses/final_5_all_45_poses.sdf.gz">5개×9포즈 gzip</a></p>
<h2>최종 목록</h2>__SCORES__<p>B10의 실제 집단은 <b>activity_only</b>입니다. 신규성 B 갈래를 similarity_only로 바꾸어 표시하지 않았습니다.</p>
<h2>주요 ADMET 백분위</h2>__ADMET__<p>↓ 낮음 선호 · ↑ 높음 선호. 실제 판정은30항목 전체이며 <a href="ADMET_30_endpoint_boundaries.csv">방향·보통·엄격 경계표</a>에 있습니다. 백분위는 실측 위험률이 아닙니다.</p>
<h2>엄격 기준 민감도</h2><p>보통5개 → 엄격4개: A01·A09·A10·B10. 공통80%, Jaccard0.80. A07은 ClinTox·DILI·SR-ATAD5의 엄격 경계를 넘습니다.</p>__STRICT__
<h2>참조 유지율</h2>__JOINT__<p>두 기준이 각각75% 유지라도 실제 교집합은63.32%입니다. 참조에 PAINS·LE를 적용한 값은 아닙니다.</p>
<h2>전체 깔때기</h2><p>주 후보/대조군과 A/B 갈래는 병렬입니다. ID와 고유 부모 구조를 구분합니다. 경계마다 문헌·보정·재도킹·사용자 설계 선택의 성격을 설명했습니다.</p><div class="funnel">__FUNNEL__</div>
<h2>보고서용 구조 · 폭160mm</h2><p><a href="figures/final_5_structures_160mm.pdf">벡터 PDF</a> · <a href="figures/final_5_structures_160mm.svg">SVG</a> · <a href="figures/final_5_structures_160mm.png">600dpi PNG</a></p><img class="structures" src="figures/final_5_structures_160mm.png" alt="확정 후보 A01 A07 A09 A10 B10의2차원 구조">
<h2>선정 포즈와5Å 근접 잔기</h2><p>주황 점선은 기하학적 근접이며 수소결합 표기가 아닙니다. <a href="figures/final_5_pocket_contacts_160mm.pdf">5쪽 포켓 PDF</a> · <a href="figures/final_5_residue_contacts_160mm.pdf">공통 잔기 비교 PDF</a> · <a href="../final_candidates/index.html">원래20개 회전 가능한3D 포켓</a></p><div class="cards">__CARDS__</div>
<p><a href="selection_policy.json">확정 정책</a> · <a href="finalization_audit.json">입력·해시 감사</a> · <a href="pose_manifest.csv">45개 포즈 추적표</a> · <a href="validation.json">결과 재검증</a></p></main></html>'''
page=page.replace('__SCORES__',ht(score_headers,score_rows)).replace('__ADMET__',ht(epheaders,eprows)).replace('__STRICT__',ht(['후보','항목','백분위','엄격 상한'],[[r.candidate_label,r.endpoint,f'{r.drugbank_percentile:.4f}',f'{r.threshold_percentile:.4f}'] for r in FAIL.itertuples()]))
page=page.replace('__JOINT__',ht(['ADMET','참조 수','용해도 통과','ADMET 통과','교집합','교집합 %'],[[r.ADMET_level,r.reference_n,r.solubility_P25_pass_n,r.ADMET_pass_n,r.joint_solubility_ADMET_n,f'{r.joint_percent:.2f}'] for r in JOINT.itertuples()]))
page=page.replace('__FUNNEL__',ht(funnel_headers[:-1],[[r.stage,f'{r.n:,}',r.count_unit,r.threshold,r.basis_and_limit] for r in FUNNEL.itertuples()])).replace('__CARDS__','\n'.join(cards))
(B/'index.html').write_text(page,encoding='utf-8')
print('Final README, funnel, captions and offline HTML written.')
