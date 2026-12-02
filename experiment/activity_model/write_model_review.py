"""Human-readable inventory and transparent full-mixture versus independent comparison."""
import json,re
from pathlib import Path
import pandas as pd
import pyarrow.parquet as pq
from enhancement_common import BASE,write

OUT=BASE/'model_review'
def main():
    inventory=json.loads((OUT/'model_inventory.json').read_text(encoding='utf-8'))
    validation=json.loads((OUT/'validation_metrics.json').read_text(encoding='utf-8'));decision=validation['decision']
    # The inference report predates these purely explanatory additions on the first run.
    decision['current_primary_score_column']='jh2_mixed_classifier_score'
    best=decision['highest_common_independent_model']
    decision['recommended_score_column_by_common_independent_AUC']='jh2_wt_classifier_score' if 'WT_classifier' in best else 'jh2_mixed_classifier_score'
    decision['recommendation_scope']='Retrospective numerical AUC leader; not statistically established superiority. Both score columns already exist for all Ro5 rows.'
    write(OUT/'validation_metrics.json',validation)
    lookup={r['model_id']:r for r in validation['results']}
    invrows=['| 모델군 | 저장 알고리즘 | 자료 전체 | 실제 가중치 학습 | validation / test | 250만 채점 |','|---|---|---:|---|---|---|']
    seen=set()
    for r in inventory:
        if r['family'] in seen:continue
        seen.add(r['family']);count=r['fit_rows']
        fitted=f"{r['fit_positive_rows']} 양성 + {r['fit_assumed_negative_rows']} 가정 음성 = {count}" if r['task']=='classification' else str(count)
        algorithms='부스팅 + GPU MLP' if r['family']!='descriptor_control' else 'LogisticRegression (물성16개)'
        role={'JH2_mixed_classifier_production':'MLP가 기존 주 점수','JH2_WT_classifier_production':'MLP가 기존 WT 보조 점수'}.get(r['family'],'미사용')
        invrows.append(f"| {r['label']} | {algorithms} | {r['dataset_rows']:,} | {fitted} | {r['validation_rows']} / {r['test_rows']} | {role} |")
    fullrows=['| 모델 | AUC | EF 1% | EF 5% | deucravacitinib 등수 / 5,448 | 447개 중 학습 포함 |','|---|---:|---:|---:|---:|---:|']
    independent=['| 공통 독립 평가 모델 | AUC | EF 1% | EF 5% |','|---|---:|---:|---:|']
    for entry in inventory:
        r=lookup[entry['model_id']];m=r['requested_mixture'];rank=r['deucravacitinib_rank']
        rankstr=str(rank['rank_min']) if rank['rank_min']==rank['rank_max'] else f"{rank['rank_min']}–{rank['rank_max']}"
        label=entry['label']+' / '+entry['algorithm']
        fullrows.append(f"| {label} | {m['ROC_AUC']:.6f} | {m['EF_1pct']['value']:.3f} | {m['EF_5pct']['value']:.3f} | {rankstr} | {r['mixture_positive_exact_fit_overlap']} |")
    for r in sorted([r for r in validation['results'] if r['independent_for_JH2_model_selection']],key=lambda r:-r['common_independent_JH2_holdout']['ROC_AUC']):
        m=r['common_independent_JH2_holdout'];entry=next(e for e in inventory if e['model_id']==r['model_id'])
        independent.append(f"| {entry['label']} / {entry['algorithm']} | {m['ROC_AUC']:.6f} | {m['EF_1pct']['value']:.3f} | {m['EF_5pct']['value']:.3f} |")
    missing=dict(classifier_447_plus_random_background=False,JH1_295=False,WT_297=False)
    write(OUT/'completion_status.json',dict(requested_model_categories_all_trained=True,missing=missing,
        saved_primary_predictors=14,descriptor_control_predictors=1,inventory_predictors=15,
        regression_full_refits_not_created='Regression checkpoints retain scaffold holdouts; fitting on all 447/295/297 was not performed and is not claimed',
        full_Ro5_scoring_models=['JH2_mixed_classifier_production_MLP','JH2_WT_classifier_production_MLP']))
    ci=decision['best_minus_current_AUC_bootstrap95CI'];current=lookup['JH2_mixed_classifier_production_MLP'];r=current['deucravacitinib_rank']
    text=f'''# 모델 상태 및 동일 혼합 집합 검증

2026-11-30. 저장된 예측 모델을 전수 확인하고 체크포인트에서 다시 추론했다. **주 모델14개 + 물성 대조1개 =15개**다. scaler는 별도 모델로 세지 않았다. 결과는 `model_inventory.json`, `validation_metrics.json`, `comparison_table.parquet`, `all_model_scores.parquet`에 있다. 재학습이나250만 재채점은 하지 않았다.

## 현재 사용 모델과 완료 여부

Ro5 통과 **2,501,912개**의 기존 주 점수는 **JH2 혼합 분류 MLP 전체 재학습본**, 보조 점수는 **JH2 WT 분류 MLP 전체 재학습본**이다. 사용한 체크포인트는 각각 아래 파일이다.

- `../enhancement/production/jh2_mixed_classifier_MLP.pt` → `jh2_mixed_classifier_score`
- `../enhancement/production/jh2_wt_classifier_MLP.pt` → `jh2_wt_classifier_score`

두 파일·스케일러의 SHA-256이 당시 full-screen checkpoint의 기록과 같은지 확인했다. 전체 Parquet의 SHA-256도 완료 기록과 일치한다. 부스팅, 회귀, JH1 모델은250만 개 주/WT 점수를 생성하는 데 사용하지 않았다.

요청한 **분류 모델(447+무작위 배경), JH1(295), WT(297)는 모두 완료**됐다. 회귀 모델은 scaffold 평가를 위해 학습 분할에만 적합했으며, ‘전체 자료295개’와 ‘실제 가중치 학습206개’를 구분해야 한다. 회귀 모델을 전체447/295/297개로 재학습한 별도 배포용 사본은 만들지 않았다. 분류 모델은 검증용과 전체 자료 재학습본을 각각 저장했다.

{chr(10).join(invrows)}

분류 개발 자료 전체는 혼합 **447 양성 + 4500 가정 음성 =4947**, WT **297 양성 +4500 가정 음성 =4797**이다. validation/test의 혼합 분류 구성은 각각67/675,68/675(양성/배경), WT는34/675,23/675다. 회귀 자료는 BindingDB P29597의 정확한 Ki/Kd/IC50/EC50 값에서 도메인별 분자 pAffinity 중앙값을 계산한 것이다. WT는 명시적 V731I 변이체150개를 제외한 집합이며, 변이 미기재 기록도 포함한다. 특징은 Morgan radius2/2048bits + RDKit16개 물성이고, 물성 대조 모델만 Morgan을 사용하지 않는다.

## 요청한 447 활성 + 5000 무작위 ChEMBL

전에 확보해 둔 **동일한 평가용 ChEMBL5000개**를 재사용했다. 분류 학습용 배경4500개와 구조가 겹치지 않는다. 다른 모델마다 배경을 새로 뽑지 않았다. 이5447개에 대해15개 모델을 저장된 가중치로 다시 추론했다.

deucravacitinib은 이447개에 없고 평가 배경에서도 제외돼 있다. 따라서 **AUC/EF는5447개로 계산**하고, 약물은 순위 확인에만1개 추가해 **5448개 중 등수**를 계산했다. 높은 점수가1등이며, 동률이면 최소~최대 등수를 표시한다. deucravacitinib은15개 모델의 실제 학습 구조 어디에도 포함되지 않았다.

{chr(10).join(fullrows)}

EF1%는상위55개, EF5%는상위273개이며 컷오프 동률은 무작위 동점 해소의 기대 양성 수를 사용했다. 이 양성 비율에서 가능한 EF 최대값은5447/447=**12.185682**다.

**요청한5447개에서 최고 AUC는 현재 사용한 혼합 분류 MLP 전체 재학습본의 {decision['highest_requested_mixture_AUC']:.9f}**다. deucravacitinib은 **{r['rank_min']} / {r['denominator']}등**이며 점수는 **{r['score']:.9f}**다. 따라서 이 표의 단순 최대값과 현재 모델은 같다.

그러나 이 모델은 양성447개 전부를 이미 학습했다. 검증용 모델도312개 또는240개를 학습했다. **이 표는 학습 데이터 중복 정도가 서로 다르므로, 이 AUC만으로 가장 일반화가 좋은 모델을 선택할 수 없다.** 특히 전체 재학습본의 높은 AUC를 독립 검증 결과라고 보고하면 안 된다.

JH1 모델의 이 표 값은 JH2 양성 라벨에 JH1 예측을 대조한 진단값이다. 높은 JH1 예측은 JH1 결합 가능성을 뜻하므로 JH2 선택성 모델의 우수성 근거가 아니다. JH1 자체의 scaffold test45개에서 MLP R²는약0.046이고 부스팅은음수였으므로 선택성 판단의 불확실성도 유지된다.

## 동일한 독립 집합으로 모델 선택

검증용 JH2 모델8개의 학습·validation scaffold 합집합을 제외했다. 기존 test 활성 **68개**와 무작위 배경 **4453개**, 총4521개가 모두에게 공통으로 남았다. 양성68개에는 WT/변이 미기재23개와 변이체45개가 포함된다. 별도 전체 재학습본은 이 양성들을 학습했으므로 여기서 독립 평가 모델로 넣지 않았다. JH1은 목표 도메인이 달라 후보 선정에서 제외했다.

{chr(10).join(independent)}

**공통 독립 집합에서 수치상 최고는 WT 분류 MLP(AUC {decision['highest_common_independent_AUC']:.6f})**이며, 현재 주 모델 계열의 혼합 분류 MLP(AUC0.986618)와 다르다. 독립 AUC 최대 모델을 쓰겠다는 기준을 적용한다면 전체 결과의 **`jh2_wt_classifier_score` 컬럼을 주 점수로 사용**하면 된다. WT 전체 재학습본으로 이미250만 개를 채점했으므로 재계산할 필요는 없다. 기존 파일·모델 설정·점수 컬럼을 임의로 덮어쓰지는 않았다.

짝지은 scaffold bootstrap500회의 WT−혼합 AUC 차이95% 구간은 **[{ci['lower']:.6f}, {ci['upper']:.6f}]**로0을 포함한다. 따라서 ‘수치상 최고’와 ‘통계적으로 입증된 우위’를 구분한다. 이 비교에 test 결과를 이용한 모델 선택 자체도 사후 비교이며, 새로운 독립 검증이 추가된 것은 아니다.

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
'''
    (OUT/'README.md').write_text(text,encoding='utf-8')
    parent=BASE/'README.md';old=parent.read_text(encoding='utf-8')
    note='''<!-- model-state-review -->
모델 상태 재검토: [15개 저장 예측기의 실제 학습 건수·동일 혼합 집합 검증·약물 순위](model_review/README.md)를 확인했다. 447+5000 요청 집합의 최고는현재 혼합 MLP 전체 재학습본(AUC0.999995)이지만 학습양성447개가 모두 포함된다. 공통 독립 집합의 수치상 최고는WT 분류 MLP(AUC0.992649)이며 혼합 MLP는0.986618이다. 독립AUC 기준을 적용하면 이미저장된 `jh2_wt_classifier_score`를 주 점수로 사용할 수 있다. 차이의95% 구간은0을 포함한다. 아래 기존추천·분포의 주 점수는혼합 모델을 사용했던 당시 기록이다.
<!-- /model-state-review -->'''
    if '<!-- model-state-review -->' in old:old=re.sub(r'<!-- model-state-review -->.*?<!-- /model-state-review -->',lambda m:note,old,flags=re.S)
    else:
        first,rest=old.split('\n',1);old=first+'\n\n'+note+'\n'+rest
    parent.write_text(old,encoding='utf-8')
    metrics=json.loads((BASE/'metrics.json').read_text(encoding='utf-8'))
    metrics['model_state_review']=dict(report='model_review/README.md',inventory='model_review/model_inventory.json',
        validation='model_review/validation_metrics.json',saved_predictors=15,requested_model_categories_all_trained=True,decision=decision)
    write(BASE/'metrics.json',metrics)
    print('REVIEW_REPORT_COMPLETE',len(text),'characters',flush=True)

if __name__=='__main__':main()
