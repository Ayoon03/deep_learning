"""Concise completed-run summary from verified artifacts; no new predictions."""
from common import *

def main():
    audit=read(BASE/'completion_audit.json')
    verified=read(BASE/'results_summary_validation.json')
    comparisons=read(BASE/'funnel_comparison.json')['results']
    policy=read(BASE/'filter_policy.json')
    assert verified['complete'] and audit['output_rows']==EXPECTED_ROWS
    names={'loose':'느슨','normal':'보통','strict':'엄격'}
    counts=[];paths=[];cutoffs=[];times=[]
    for r in verified['summary']:
        name=names[r['level']]
        counts.append(f"| {name} | {r['ADMET_only_pass']:,} ({r['ADMET_only_percent']:.2f}%) | {r['active_ADMET']:,} | **{r['final_organic']:,}** | {r['original_candidate_retention_percent']:.2f}% |")
        paths.append(f"| {name} | 활성 → 유기 → ADMET | 2,501,912 → 14,466 → 14,322 → **{r['final_organic']:,}** |")
        paths.append(f"| {name} | ADMET → 활성 → 유기 | 2,501,912 → {r['ADMET_only_pass']:,} → {r['active_ADMET']:,} → **{r['final_organic']:,}** |")
        level=next(x for x in policy['strictness_levels'] if x['name']==r['level'])
        cutoffs.append(f"| {name} | {level['target_reference_retention']:.0%} | {r['reference_actual_retention_percent']:.2f}% | ≤ {r['low_preferred_max_percentile']:.4f} | ≥ {r['high_preferred_min_percentile']:.4f} |")
        times.append(f"| {name} | {r['activity_first_estimated_minutes']:.2f}분 | {r['ADMET_first_estimated_hours']:.2f}시간 |")
    total_seconds=audit['processing_seconds']
    hours=int(total_seconds//3600);minutes=int(total_seconds%3600//60);seconds=total_seconds%60
    text=f'''# ADMET-AI 전체 실행 결과 요약

**Ro5 통과 2,501,912개 전체 처리·병합·깔때기 비교를 완료했다. 실패·누락은 0개다.**
완료 시각: 2026-12-01 18:24 KST. 51개 저장 배치(50,000행 × 50 + 1,912행)를 단일 Parquet로 병합했다.

배치 처리 시간 합계는 **{hours}시간 {minutes}분 {seconds:.0f}초**, 관측 최대 RAM은 **{audit['peak_process_tree_RSS_bytes']/GIB:.2f} GiB**로 4 GiB 예산 이내다. 처리 시간은 예측·내부 저장·배치 조립 합계이며, 중간 안내·최종 병합·보고서 생성은 별도다. 최종 병합은 {audit['final_merge_seconds']:.1f}초 걸렸다. GPU는 RTX 4060이며 도킹은 실행하지 않았다.

단일 결과는 114열이며, 이 중 104열이 52개 원점수와 52개 백분위다. 파일 크기는 {(BASE/'admet_ai_ro5_all.parquet').stat().st_size/GIB:.2f} GiB다.

## 통과 수

주 활성 조건은 **혼합 MLP ≥ 0.1**이다. WT 점수와의 교집합을 독립 검증으로 사용하지 않았다. 기존 활성 통과 14,466개에서 금속·무기 제외 후 **14,322개**가 주 후보 집합이다.

| 기준 | Ro5 전체에서 ADMET 단독 통과 | 활성 ∩ ADMET, 유기 제외 전 | 최종 유기 후보 | 기존 14,322개 중 유지율 |
|---|---:|---:|---:|---:|
{chr(10).join(counts)}

## 깔때기 순서 비교

| 기준 | 적용 순서 | 단계별 분자 수 |
|---|---|---|
{chr(10).join(paths)}

두 순서의 최종 집합은 **각 기준에서 100% 동일**하다. 교집합은 느슨 **11,355개**, 보통 **7,278개**, 엄격 **3,304개**이며 Jaccard는 모두 1.0이다. 서로 다른 최종 후보를 만드는 비교가 아니라, 같은 최종 조건에 도달하는 데 필요한 중간 계산량의 비교다.

동일한 점수·임계값·유기 조건을 고정하면 필터 적용 순서가 바뀌어도 최종 교집합은 같아야 한다. 실제 ID 집합으로 이를 확인했고 **엄격 ⊆ 보통 ⊆ 느슨**도 확인했다. 활성 먼저 수행하면 ADMET 계산 대상을 2,501,912개에서 14,322개로 줄일 수 있다. 이번 전체 계산은 ADMET 단독 분포와 순서별 중간 통과 수를 직접 확인하기 위해 수행했다.

## 참조와 경계값

공식 ADMET-AI v_1.3.1의 **승인 약물 2,579개 목록 전체**를 가져와 후보와 같은 **ADMET-AI 2.0.1**로 다시 예측했다. 현재 패키지의 기본 2,845개에서 임의 추출하지 않았고, 옛 모델의 예측값을 새 모델 출력과 섞지 않았다.

기존 방향 표에서 명확한 방향이 있는 **학습 endpoint 30개를 동시에 적용**했을 때 승인 약물 참조의 90%·75%·50%가 통과하도록 보정했다. 동점은 같은 판정으로 유지하므로 실제 참조 통과율은 목표보다 조금 높다. 이는 ChEMBL 후보도 같은 비율로 통과시킨다는 뜻이 아니다.

| 기준 | 목표 승인 약물 통과율 | 실제 승인 약물 통과율 | 낮음 선호 항목 백분위 | 높음 선호 항목 백분위 |
|---|---:|---:|---:|---:|
{chr(10).join(cutoffs)}

독성·상호작용 위험 점수는 낮음 선호, 흡수·투과·용해도는 높음 선호를 적용했다. BBB 투과, 혈장 단백 결합, 분포용적, 반감기, 청소율, CYP 기질 등 맥락 의존 항목은 저장만 하고 필터에 쓰지 않았다. 항목별 전체 경계는 [endpoint_thresholds.tsv](endpoint_thresholds.tsv)와 [README](README.md)에 있다.

**안전성 인증 기준이 아니라 깔때기 순서 비교용 기준이다.** 승인 약물 참조의 모델 예측 분포 안에 있다는 것만으로 실제 독성·흡수·임상 적합성이 검증되지는 않는다.

## 계산 시간 해석

전체 ADMET 배치 처리 실측은 약 **7.46시간**이다. 아래 경로별 합계는 **실측과 비례 추정을 조합한 비교값**이며 두 경로를 각각 새로 실행해 재측정한 값이 아니다.

| 기준 | 활성 먼저: 추정 합계 | ADMET 먼저: 추정 합계 |
|---|---:|---:|
{chr(10).join(times)}

활성 먼저의 ADMET 비용은 실제 내부 배치 시간을 해당 후보 비율로 배분해 약 160.2초로 추정했다. 기존 활성 단계 779.6초는 주 모델·WT·유사도를 포함한 전체 활성 파이프라인 실측이며, 주 MLP 추론만의 시간이 아니다. ADMET 이후 활성 계산 시간은 통과 분자 수에 비례해 추정했다. 유기 필터 시간과 최종 병합·보고서는 합계에서 제외했다. 따라서 이 수치를 확정적인 속도 향상 배수로 인용하면 안 된다.

## 결과 파일과 검증

- [전체 2,501,912행 Parquet](admet_ai_ro5_all.parquet)
- 최종 후보: [느슨 11,355개](final_candidates_loose.parquet), [보통 7,278개](final_candidates_normal.parquet), [엄격 3,304개](final_candidates_strict.parquet)
- [깔때기 비교 표](funnel_comparison.tsv), [단계별 개수·시간 표](funnel_stage_counts_and_times.tsv)
- [세 단계 전체 판정 행렬](decision_matrix.parquet), [실패 목록 — 0행](failed_molecules.parquet)
- [완료 감사](completion_audit.json), [이번 요약의 독립 대조 기록](results_summary_validation.json)

최종 후보 Parquet는 ID·활성 점수·ADMET 판정 등의 선택 결과다. 52개 endpoint 전체 수치는 전체 Parquet에 있으며 `chembl_id`로 연결할 수 있다.

요약 시점에 전체 파일 SHA-256, 2,501,912행 및 고유 ChEMBL ID 수, 51개 배치와 마지막 1,912행, 임계값 정책 해시, 통과 개수 및 최종 후보 ID 집합을 다시 대조했다. 원본 입력은 보존됐다.
'''
    (BASE/'RESULTS_SUMMARY.md').write_text(text,encoding='utf-8')
    print('Saved',BASE/'RESULTS_SUMMARY.md')

if __name__=='__main__':main()
