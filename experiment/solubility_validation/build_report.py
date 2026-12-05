"""Render the saved, same-model reference calibration and proposed candidate decisions."""
from pathlib import Path
import html,json
import pandas as pd

B=Path(__file__).resolve().parent
C=pd.read_parquet(B/'candidates_20_updated_solubility.parquet')
R=pd.read_parquet(B/'approved_2579_same_model_logS.parquet')
BENCH=pd.read_parquet(B/'benchmark_drugs_logS.parquet')
DIST=pd.read_parquet(B/'reference_distribution_summary.parquet')
RULES=pd.read_parquet(B/'solubility_threshold_comparison.parquet')
COMBINED=pd.read_parquet(B/'combined_candidate_counts.parquet')
FUNNEL=pd.read_parquet(B/'sequential_filter_counts.parquet')
SENS=pd.read_parquet(B/'reference_scope_sensitivity.parquet')
AUDIT=json.loads((B/'preparation_and_prediction_audit.json').read_text(encoding='utf-8'))
RULE_NAMES={'original_neg4':'기존 −4','reference_P10':'참조 P10 / 약 90% 유지','reference_P25':'참조 P25 / 약 75% 유지 (제안)','reference_P50':'참조 P50 / 약 50% 유지'}
LEVEL_NAMES={'loose':'느슨','normal':'보통','strict':'엄격'}
SCOPE_NAMES={'all_2579':'전체 참조 집합','within_training_descriptor_ranges':'학습 특징 최솟값~최댓값 안',
    'single_fragment_only':'단일 연결 성분만','single_fragment_and_within_ranges':'단일 성분 + 학습 특징 범위 안'}

def table(headers,rows):
    return '\n'.join(['| '+' | '.join(headers)+' |','| '+' | '.join(['---']*len(headers))+' |']+
        ['| '+' | '.join(str(v).replace('|','/') for v in row)+' |' for row in rows])

def fmt(v,n=3):return f'{v:.{n}f}'
def yes(v):return '통과' if v else '미달'
def labels(mask):return '·'.join(C.loc[mask,'candidate_label'])

bench_table=table(['약물','교수님 예측 logS','교수님 참조 백분위','기존 ≥ −4','새 P25'],[
    [r['name'],fmt(r['professor_pred_logS'],4),fmt(r['professor_reference_percentile'],2),yes(r['pass_original_logS_ge_neg4']),yes(r['pass_reference_P25'])]
    for r in BENCH.to_dict('records')])
dist_table=table(['2,579개에 적용한 모델','중앙값','25~75% 구간','≥ −4 개수','≥ −4 비율'],[
    [r['model'],fmt(r['median_logS'],4),f"{r['quantile_0.25']:.4f} ~ {r['quantile_0.75']:.4f}",int(r['pass_logS_ge_neg4_n']),f"{r['pass_logS_ge_neg4_percent']:.2f}%"]
    for r in DIST.to_dict('records')])
rule_table=table(['용해도 기준','교수님 logS 경계','참조 통과','통과율','20개 중 용해도 통과'],[
    [RULE_NAMES[r['rule']],fmt(r['threshold'],6),f"{r['reference_pass_n']:,}/2,579",f"{r['reference_pass_percent']:.2f}%",r['candidate_solubility_pass_n']]
    for r in RULES.to_dict('records')])
new=C[C.proposed_solubility_pass].sort_values('candidate_label')
strict=C[C.combined_reference_P25_strict].sort_values('candidate_label')
comparison_rows=[]
for level in LEVEL_NAMES:
    old=COMBINED[(COMBINED.solubility_rule=='original_neg4')&(COMBINED.ADMET_level==level)].iloc[0]
    newlevel=COMBINED[(COMBINED.solubility_rule=='reference_P25')&(COMBINED.ADMET_level==level)].iloc[0]
    comparison_rows.append([LEVEL_NAMES[level],old.combined_pass_n,newlevel.combined_pass_n,newlevel.labels.replace(';','·')])
comparison_table=table(['기존 ADMET 단계 + PAINS 음성 + LE ≥ 0.30','이전 −4 기준','새 P25 기준','새 기준 통과 후보'],comparison_rows)
all_table=table(['후보','ID','교수님 logS','참조 백분위','기존 −4','새 P25','결합 느슨','결합 보통','결합 엄격'],[
    [r.candidate_label,r.chembl_id,fmt(r.professor_pred_logS_recomputed,4),fmt(r.professor_approved_2579_percentile,2),
     yes(r.solubility_pass_original_neg4),yes(r.proposed_solubility_pass),yes(r.combined_reference_P25_loose),yes(r.combined_reference_P25_normal),yes(r.combined_reference_P25_strict)]
    for r in C.itertuples()])
strict_table=table(['후보','ID','affinity','CNNscore','CNNaffinity','LE','교수님 logS','참조 백분위'],[
    [r.candidate_label,r.chembl_id,fmt(r.affinity,4),fmt(r.CNNscore,4),fmt(r.CNNaffinity,4),fmt(r.ligand_efficiency_docking,4),
     fmt(r.professor_pred_logS_recomputed,4),fmt(r.professor_approved_2579_percentile,2)] for r in strict.itertuples()])
funnel_table=table(['ADMET 단계','용해도 후','ADMET 후','PAINS 후','LE 후','단계별 신규 제외'],[
    [LEVEL_NAMES[level],*FUNNEL[(FUNNEL.solubility_rule=='reference_P25')&(FUNNEL.ADMET_level==level)].remaining_n.tolist(),
     ' → '.join(map(str,FUNNEL[(FUNNEL.solubility_rule=='reference_P25')&(FUNNEL.ADMET_level==level)].newly_excluded_n.tolist()))] for level in LEVEL_NAMES])
sens_table=table(['참조 범위','참조 수','중앙값','≥ −4 비율','P25 경계','후보 용해도 통과','엄격 결합 통과'],[
    [SCOPE_NAMES[r.reference_scope],r.reference_n,fmt(r.median_logS,4),f'{r.percent_ge_neg4:.2f}%',fmt(r.P25_threshold,6),r.candidate_sol_pass_n,r.labels.replace(';','·')]
    for r in SENS[SENS.ADMET_level=='strict'].itertuples()])
threshold=float(RULES.loc[RULES.rule=='reference_P25','threshold'].iloc[0])

readme=f'''# 용해도 기준의 승인 약물 참조 검토 — 2026-12-05

**제안: 교수님 모델의 고정 logS ≥ −4 대신, 같은 모델로 계산한 승인 약물 참조 집합의 하위 25백분위 이상을 검토 기준으로 사용한다. 경계는 logS ≥ {threshold!r}이며, 원래 20개에 재적용했다. 최종 후보 확정은 하지 않았다.**

[결과 및 기준 비교 HTML](index.html) · [20개 전체 판정 CSV](candidates_20_updated_solubility.csv) · [계산·입력 해시 기록](preparation_and_prediction_audit.json) · [재검증 기록](validation.json)

## 같은 모델로 예측한 두 기준 약물

{bench_table}

단위는 log10(mol/L)이며 높을수록 용해도가 높다. 승인 약 deucravacitinib과 임상 약 TAK-279 모두 기존 −4 기준에 미달한다. 따라서 −4를 이 모델에서 승인 약물에 필수적인 조건으로 해석할 수 없다. 다만 두 약의 통과 여부만으로 최적 경계나 모델 정확도가 결정되는 것은 아니다.

deucravacitinib은 기존 PubChem CID 134821691 구조를 사용했고 중수소 3개를 보존했다. TAK-279는 RCSB ZSB 구조의 SMILES를 사용하고 원래 공결정 SDF와 InChIKey가 일치함을 확인했다. 두 구조는 교수님 모델의 Delaney 학습 집합에 없고, 6개 특징의 학습 최솟값~최댓값 안에 있다. deucravacitinib은 참조 집합에도 DB16650으로 포함되어 있으며 예측값이 정확히 일치한다. TAK-279는 이 승인 참조 집합에 없다. [구조·예측·포함 여부 CSV](benchmark_drugs_logS.csv) · [RCSB ZSB](https://www.rcsb.org/ligand/ZSB)

FDA의 deucravacitinib 제품 설명은 용해도가 pH에 의존하며 pH 증가에 따라 감소한다고 명시한다. 현재 구조 기반 모델은 pH·용량·제형을 입력받지 않는다. 승인 여부만으로 특정 조건의 logS를 보장할 수 없으며, 위 수치는 실측값이 아니다. [FDA 제품 설명, Section 11](https://www.accessdata.fda.gov/drugsatfda_docs/label/2026/214958s006sdn685lbl.pdf)

## 승인 약물 참조 2,579개 분포

{dist_table}

**첫 행이 현재 후보의 용해도와 직접 비교할 분포다.** ADMET-AI가 배포했던 2,579개 참조 구조 모두에 기존 교수님 모델을 새로 적용했다. 두 번째 행은 같은 2,579개 구조에 대해 이전 작업에서 계산한 ADMET-AI 2.0.1의 Solubility_AqSolDB 예측값이며 구분해 보존했다. ADMET-AI의 원시 logS 경계나 기존 백분위를 교수님 모델 값에 적용하지 않았다. deucravacitinib의 ADMET-AI 예측은 −5.2296으로 교수님 모델의 −4.3236과도 다르다. TAK-279의 ADMET-AI 신규 추론은 이 작업에 포함하지 않았다.

참조 집합의 ID·이름·SMILES·순서가 동결한 v1.3.1 배포 자료와 모두 일치한다. v1.3.1의 **구성원 목록**을 유지하되 ADMET 점수는 이전에 재추론한 2.0.1 값이다. 여기서 “승인 약물 2,579개”는 이 동결된 패키지 참조 목록을 가리킨다. 모든 항목의 현재 승인 상태나 경구 투여 여부를 다시 검증한 목록은 아니다. 잘못된 SMILES와 누락 예측은 0개다. [2,579개 전체 예측 CSV](approved_2579_same_model_logS.csv) · [분포 통계](reference_distribution_summary.csv)

![중앙 구간 CDF와 기준 약물 위치](figures/approved_logS_CDF_and_benchmarks.png)

위 확대 그림은 x축 −12~3 구간이다. 교수님 예측 75개가 −12 미만이며 그림 밖으로 표시되지만 통계·백분위 계산에서는 모두 포함했다. [전체 범위 히스토그램 PNG](figures/approved_logS_distributions_full_range.png) · [전체 범위 PDF](figures/approved_logS_distributions_full_range.pdf) · [CDF PDF](figures/approved_logS_CDF_and_benchmarks.pdf)

## 경계 제안과 근거

{rule_table}

−4는 같은 교수님 모델에서 승인 참조의 약 절반만 통과시키며 두 TYK2 기준 약물도 제외한다. 이번 탐색적 비교에는 **승인 참조 약 75% 유지(P25)**를 제안한다. 이전 ADMET 비교에 사용한 보통 단계의 75% 보존 목표를 단일 용해도 항목에도 차용해 선택 강도를 설명할 수 있도록 했다. 75%가 실험적으로 최적인 비율이라는 근거는 없으며, 이는 참조 분포에 근거한 연구용 선별 정책이다. 두 약을 반드시 통과시키도록 경계를 개별 약물 값에 맞춘 것은 아니다. P10/P25/P50 대안과 결과를 함께 남겨 선택에 따른 변화를 확인할 수 있게 했다.

실제 계산은 `numpy.quantile(reference_logS, 0.25, method='lower')`와 **반올림하지 않은 경계에 대한 ≥ 비교**다. 참조 1,935/2,579개(75.0291%)가 통과한다. 표의 −5.407은 표시용이며 실행값은 정책 JSON에 저장했다. 이는 약 3.92 µM에 해당하는 **예측** 농도이며 이를 최소 실험 용해도 요구량으로 검증한 것은 아니다. P10은 약 90% 참조를 유지하나 이번 20개를 모두 통과시키고, P50은 기존 −4와 같은 5개만 남긴다.

각 후보의 새 `professor_approved_2579_percentile`은 같은 교수님 모델 예측의 참조 내 백분위다. 높을수록 유리하며 scipy의 `percentileofscore(kind='rank')`를 썼다. 기존 `Solubility_AqSolDB_drugbank_approved_percentile`과 별도 컬럼이다. **고정 참조·고정 모델에서 백분위는 logS의 단조 변환이므로 순위나 예측 정확도를 개선하지 않는다.** 경계의 선택 강도를 설명하고 추적하기 쉬운 장점이 있다. 모델이나 참조 집합을 바꾸면 경계를 다시 계산해야 한다. [실행용 제안 정책](proposed_solubility_policy.json) · [네 가지 경계 비교](solubility_threshold_comparison.csv)

## 20개 재선별 결과

용해도만 적용하면 **13개 통과, 7개 제외**다. 통과: **{labels(C.proposed_solubility_pass)}**. 제외: {labels(~C.proposed_solubility_pass)}.

{comparison_table}

ADMET은 이전 30개 방향성 endpoint의 느슨·보통·엄격 정책 그대로다. BBB·혈장 단백 결합·분포용적·반감기 등 맥락 의존 항목을 새로 넣지 않았다. 기존 ADMET 정책에는 별도 모델의 Solubility_AqSolDB도 있으므로 위 결합 결과는 두 용해도 모델을 함께 요구하는 정책이다. 서로 독립된 검증 두 개로 해석하지 않는다. PAINS 검출 제외, 도킹 LE ≥ 0.30, 원래 CNNscore ≥ 0.80 조건도 유지한다. 75%는 새 **단일 용해도 항목의 참조 유지율**이고, 기존 ADMET 보통 75%는 **30항목 전체의 공동 참조 유지율**이므로 결합 통과율이 75%가 되는 것은 아니다.

### 엄격 ADMET까지 통과하는 검토 후보 4개

{strict_table}

이전 −4 기준의 A09·B10에 **A01·A10**이 추가된다. 원래 두 갈래에서 A는 점수 우선/both 집단, B는 신규성 우선이며 B10이 유지된다. 네 분자는 PAINS 미검출, LE ≥ 0.30, 기존 ADMET 엄격 조건을 모두 만족한다. 이는 계산상 제안이며 실제 용해도·결합력·안전성의 확인이나 최종 후보 확정이 아니다.

[용해도만 통과한 13개](solubility_only_pass_13.csv) · [느슨 결합 9개](proposed_loose_updated.csv) · [보통 결합 5개](proposed_normal_updated.csv) · [엄격 결합 4개](proposed_strict_updated.csv)

### 단계별 신규 제외: 용해도 → ADMET → PAINS → LE

{funnel_table}

모든 단계는 원래 20개에서 시작한다. 단독 제외 수를 더하지 않고 앞 단계 통과자에게 다음 단계를 적용했다. 예를 들어 엄격 조건은 용해도에서 7개, ADMET에서 추가 9개를 제외하여 4개가 남으며 PAINS와 LE에서 추가 제외는 없다. [후보별 단계별 제외 기록](sequential_filter_counts.csv)

### 20개 전체 판정

{all_table}

![20개 용해도와 이전·제안 경계](figures/candidate_logS_old_vs_new.png)

## 참조 범위와 예측의 한계

참조 2,579개에는 **분리된 연결 성분이 있는 구조 246개(9.54%)**가 있다. 염·복합 성분을 일괄 분리하지 않고 배포된 SMILES 전체에 교수님 특징 함수를 적용했다. 또한 **351개(13.61%)**가 Delaney 학습 자료의 6개 특징 중 하나 이상에서 최솟값~최댓값 밖에 있다. 이 범위 점검은 외삽의 경고 지표이며 엄밀한 적용영역 검증은 아니다.

가장 낮은 교수님 예측은 DB13085, Lumefantrine co-artemether의 **−51.2175**다. 입력에 여러 성분이 포함되고 전체 분자량과 logP가 학습 범위를 크게 벗어난다. 물리적으로 신뢰할 실측 용해도로 해석하지 않는다. 값을 잘라내거나 주 분석에서 몰래 제외하지 않았고 원본 예측·구조·특징을 보존했다. [범위 점검된 구조와 사유](reference_domain_or_multifragment_flags.csv) · [특징별 학습·참조 범위](descriptor_ranges.csv)

다음은 참조 범위를 바꿔 P25를 다시 계산한 **민감도 분석**이다. 주 결과는 요청대로 2,579개 전체를 유지한다.

{sens_table}

범위를 제한하면 교수님 P25 경계가 약 −4.96~−5.44로 바뀌며, 용해도 통과 수는 9~13개다. 하지만 **기존 엄격 ADMET·PAINS·LE까지 통과하는 A01·A09·A10·B10은 네 가지 범위에서 모두 동일**하다. 범위 제한에 따라 느슨·보통 후보 수는 바뀔 수 있으며 전체 결과는 [민감도 CSV](reference_scope_sensitivity.csv)에 있다. 이 안정성은 참조 구성에 대한 민감도이지 외부 실험 검증은 아니다.

기존 교수님 모델의 외부 골격 분할 heldout MAE는 **0.700406 log 단위**(103개)다. 승인 참조의 실측 용해도를 수집하지 않았으므로 여기서 새로운 MAE나 정확도를 검증한 것은 아니다. 승인 참조 중 88개는 Delaney 학습 구조와 정확히 겹치므로 승인 집합을 전부 독립 외부 시험 집합이라고 부를 수 없다. 두 기준 약물은 학습 구조와 겹치지 않는다. 평균 MAE를 각 개별 후보의 신뢰구간으로 변환하지 않았다. 경계 근처 점수 차이만으로 실험적 우열을 확정하지 않는다.

## 재현·원본 보존·출처

기존 `professor_solubility_model.joblib`을 그대로 로드했다. 특징은 원래 `feat` 함수 AST만 가져와 계산했고 학습 코드를 다시 실행하지 않았다. 모델은 Delaney 1,128개 중 학습 1,025개로 만든 StandardScaler + MLPRegressor(32,16)이며 전체 자료 재학습은 하지 않았다. 20개 재계산값과 저장값의 최대 차이는 **{AUDIT['old20_prediction_max_abs_difference']}**다. deucravacitinib의 중수소와 TAK-279의 입체화학을 보존했다. 2,579+2+20개 특징을 만들고 완전히 같은 6개 특징은 한 번 예측해 재사용하여 부동소수점 차이로 동일 구조의 백분위가 달라지는 것을 방지했다.

모델 SHA-256: `{AUDIT['professor_model_sha256']}`. 원본 모델·predict.py·기존 후보·참조 자료의 SHA-256이 실행 전후 같음을 확인했다. 버전: `{json.dumps(AUDIT['versions'],ensure_ascii=False)}`. 현재 환경의 RDKit 버전이 초기 실행 환경과 다르지만 기존 후보 20개 예측값은 정확히 재현됐다.

새 CSV/parquet에는 원본 열을 보존했다. `pass_logS_ge_neg4` 및 과거 `proposed_all_criteria_*` 같은 기존 열은 **이전 분석 결과**다. 이번 판정에는 `proposed_solubility_pass`와 `proposed_all_criteria_*_updated` 또는 `combined_reference_P25_*`를 사용한다. `final_selection_confirmed=False`다. 새 정책은 이 20개의 재분석에 적용했으며 원본 predict.py나 전체 라이브러리 필터를 변경하지 않았다.

프로젝트 루트에서 재현:

```powershell
.\\experiment\\admet_ai\\.venv\\Scripts\\python.exe experiment/solubility_validation/analyze_solubility.py
.\\experiment\\admet_ai\\.venv\\Scripts\\python.exe experiment/solubility_validation/build_report.py
.\\experiment\\admet_ai\\.venv\\Scripts\\python.exe experiment/solubility_validation/validate_results.py
```

- 교수님 제공 `predict.py` 및 `delaney-processed.csv`, 저장된 모델과 기존 [용해도 README](../solubility/README.md).
- [ADMET-AI v1.3.1 승인 참조 구조 원본](https://raw.githubusercontent.com/swansonk14/admet_ai/v_1.3.1/admet_ai/resources/data/drugbank_approved.csv); [기존 2.0.1 재추론 감사](../admet_ai_full/reference/reference_reprediction_audit.json).
- [PubChem CID 134821691](https://pubchem.ncbi.nlm.nih.gov/compound/134821691): 기존 저장 JSON과 감사된 구조를 사용했다. 이번 웹 열람은 접근 확인 화면에 막혀 새로 확인했다는 근거로 쓰지 않았다.
- [RCSB ZSB](https://www.rcsb.org/ligand/ZSB), [FDA deucravacitinib label](https://www.accessdata.fda.gov/drugsatfda_docs/label/2026/214958s006sdn685lbl.pdf), [Takeda의 zasocitinib 임상/심사 상태 발표](https://www.takeda.com/newsroom/newsreleases/2026/fda-priority-review-zasocitinib-psoriasis/). 문헌·제품 설명은 해석과 구조 확인에 사용했으며 이 보고서의 logS·백분위는 로컬 계산이다.
- RDKit·Matplotlib 작업 지침: Kassis et al. (2026), [Scientific Agent Skills](https://doi.org/10.48550/arXiv.2609.00065).
'''
(B/'README.md').write_text(readme,encoding='utf-8')

# Small offline comparison view: all values are from saved tables, no re-inference in the browser.
cards=''.join(f'<article><h2>{html.escape(r.name)}</h2><strong>{r.professor_pred_logS:.3f}</strong><p>교수님 logS · 참조 {r.professor_reference_percentile:.2f}백분위</p><p>기존 −4 미달 · 새 P25 통과</p></article>' for r in BENCH.itertuples())
display=C[['candidate_label','chembl_id','professor_pred_logS_recomputed','professor_approved_2579_percentile','affinity','CNNscore','CNNaffinity','ligand_efficiency_docking','pass_PAINS','pass_LE_ge_0p30','pass_ADMET_loose','pass_ADMET_normal','pass_ADMET_strict']]
data=json.dumps(display.to_dict('records'),ensure_ascii=False,allow_nan=False)
ruledata=json.dumps(RULES[['rule','threshold','reference_pass_n','reference_pass_percent']].to_dict('records'),ensure_ascii=False,allow_nan=False)
options=''.join(f'<option value="{r.rule}" {"selected" if r.rule=="reference_P25" else ""}>{html.escape(RULE_NAMES[r.rule])}</option>' for r in RULES.itertuples())
page='''<!doctype html><html lang="ko"><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1"><title>용해도 기준 재검토</title>
<style>body{font-family:system-ui,"Malgun Gothic",sans-serif;margin:0;background:#f5f7fa;color:#17283b}main{max-width:1200px;margin:auto;padding:32px}h1{font-size:30px}h2{font-size:20px}.cards{display:flex;gap:18px;flex-wrap:wrap}article{background:white;padding:24px;border-radius:12px;flex:1;min-width:250px}strong{font-size:28px}p{line-height:1.7}img{width:100%;background:white;border-radius:8px;margin:16px 0}label{display:inline-block;margin:10px 20px 10px 0}select{padding:10px;font:inherit}table{border-collapse:collapse;width:100%;background:white}th,td{padding:10px;text-align:left;border-bottom:1px solid #ddd;white-space:nowrap}th{background:#e5edf3}td.good{color:#007451;font-weight:bold}tr.fail{color:#666}a{color:#00649a}.scroll{overflow-x:auto}.note{background:#fff5df;padding:16px;border-left:4px solid #bb8115}small{color:#596578}.metric{font-size:21px;font-weight:700}</style>
<main><h1>용해도 기준을 승인 약물 참조와 비교</h1><p>2026-12-05 · 동일한 교수님 모델 · 동결된 2,579개 참조 · 원래 후보 20개 · <b>최종 후보 미확정</b></p>
<p><a href="README.md">근거·한계 README</a> · <a href="candidates_20_updated_solubility.csv">20개 전체 CSV</a> · <a href="approved_2579_same_model_logS.csv">참조 2,579개 CSV</a> · <a href="proposed_strict_updated.csv">새 엄격 조건 4개 CSV</a></p>
<div class="cards">__CARDS__</div>
<p>교수님 모델: 승인 참조 중앙값 <b>−3.929</b>, ≥ −4는 <b>51.18%</b>. ADMET-AI 자체 모델: 중앙값 <b>−3.099</b>, ≥ −4는 <b>68.17%</b>. 두 모델의 원시 점수와 백분위를 구분합니다.</p>
<img src="figures/approved_logS_CDF_and_benchmarks.png" alt="같은 교수님 모델과 ADMET-AI 모델의 참조 분포 및 두 기준 약물 위치">
<p><a href="figures/approved_logS_distributions_full_range.png">예측을 제거하지 않은 전체 범위 분포</a> · <a href="reference_distribution_summary.csv">분포 수치</a></p>
<h2>기준별 후보 비교</h2><p>제안은 참조 P25, 약 75% 유지입니다. 결합 비교에서는 기존 PAINS 제외와 LE ≥ 0.30을 함께 적용합니다. ADMET 경계는 기존 30항목 정책 그대로입니다.</p>
<label>교수님 용해도 <select id="rule">__OPTIONS__</select></label><label>추가 조건 <select id="level"><option value="only">용해도만</option value="loose">느슨 ADMET + PAINS + LE</option><option value="normal">보통 ADMET + PAINS + LE</option><option value="strict" selected>엄격 ADMET + PAINS + LE</option></select></label><label><input type="checkbox" id="showall" checked>탈락 후보도 표시</label>
<p id="counts" class="metric" aria-live="polite"></p><p id="coverage"></p><div class="scroll"><table><thead><tr><th>후보</th><th>ID</th><th>logS</th><th>참조 백분위</th><th>affinity</th><th>CNNscore</th><th>CNNaffinity</th><th>LE</th><th>판정 / 미달 기준</th></tr></thead><tbody id="rows"></tbody></table></div>
<img src="figures/candidate_logS_old_vs_new.png" alt="후보 20개 예측 용해도와 두 기준의 비교">
<p class="note">이 분석은 실측 용해도에 대한 정확도 검증이 아닙니다. 참조 중 351개는 학습 특징 범위를 벗어나고 246개는 여러 연결 성분을 포함합니다. 참조 범위를 달리해 P25를 계산해도 엄격 조건의 A01·A09·A10·B10은 유지됩니다. pH·제형·용량은 현재 모델의 입력이 아닙니다. 백분위는 계산상 선별 정책이며 약물 안전성이나 개발 가능성을 인증하지 않습니다.</p>
<p><a href="reference_scope_sensitivity.csv">참조 범위 민감도</a> · <a href="preparation_and_prediction_audit.json">모델·입력 해시와 실행 감사</a> · <a href="../final_candidates/index.html">원래 후보 구조와 포켓 자료</a></p></main>
<script>const candidates=__DATA__,rules=__RULEDATA__;function update(){const rule=rules.find(x=>x.rule===document.getElementById('rule').value),level=document.getElementById('level').value,all=document.getElementById('showall').checked;let n=0;const rows=candidates.map(c=>{const failures=[];if(c.professor_pred_logS_recomputed<rule.threshold)failures.push('용해도');if(level!=='only'){if(!c['pass_ADMET_'+level])failures.push('ADMET');if(!c.pass_PAINS)failures.push('PAINS');if(!c.pass_LE_ge_0p30)failures.push('LE');}const pass=!failures.length;if(pass)n++;if(!pass&&!all)return '';return `<tr class="${pass?'':'fail'}"><td>${c.candidate_label}</td><td>${c.chembl_id}</td><td>${c.professor_pred_logS_recomputed.toFixed(4)}</td><td>${c.professor_approved_2579_percentile.toFixed(2)}</td><td>${c.affinity.toFixed(4)}</td><td>${c.CNNscore.toFixed(4)}</td><td>${c.CNNaffinity.toFixed(4)}</td><td>${c.ligand_efficiency_docking.toFixed(4)}</td><td class="${pass?'good':''}">${pass?'통과':failures.join(', ')}</td></tr>`;});document.getElementById('rows').innerHTML=rows.join('');document.getElementById('counts').textContent=`20개 중 ${n}개 통과 · ${20-n}개 제외`;document.getElementById('coverage').textContent=`교수님 logS ≥ ${rule.threshold.toFixed(6)} · 용해도 단독 참조 통과 ${rule.reference_pass_n}/2,579 (${rule.reference_pass_percent.toFixed(2)}%). 표시값이 아닌 원래 정밀도로 판정합니다.`;}for(const id of ['rule','level','showall'])document.getElementById(id).addEventListener('change',update);update();</script></html>'''
page=page.replace('__CARDS__',cards).replace('__OPTIONS__',options).replace('__DATA__',data).replace('__RULEDATA__',ruledata)
(B/'index.html').write_text(page,encoding='utf-8')
print(json.dumps({'README_written':True,'HTML_written':True,'solubility_only_n':len(new),'strict_labels':strict.candidate_label.tolist()},ensure_ascii=False))
