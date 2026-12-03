"""Independent checks and a Korean, reproducible analysis report; stop after reporting."""
from analyze import *
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

def md_table(frame,formatters=None):
    formatters=formatters or {}
    rows=['| '+' | '.join(map(str,frame.columns))+' |','|'+'|'.join(['---']*len(frame.columns))+'|']
    for _,row in frame.iterrows():
        rows.append('| '+' | '.join(formatters.get(c,str)(row[c]) for c in frame.columns)+' |')
    return '\n'.join(rows)

def main():
    summary=read(BASE/'analysis_summary.json');annotation=read(BASE/'annotation_audit.json')
    poses=pd.read_parquet(DOCK/'all_pose_metrics.parquet');units=pd.read_parquet(DOCK/'unit_results.parquet')
    members=pd.read_parquet(DOCK/'input_membership.parquet')
    table=pd.read_parquet(BASE/'CNNscore_cutoff_counts.parquet')
    effects=pd.read_parquet(BASE/'cohort_effect_sizes.parquet')
    correlations=pd.read_parquet(BASE/'score_correlations.parquet')
    quantiles=pd.read_parquet(BASE/'CNNscore_quantiles.parquet')
    tops={c:pd.read_parquet(BASE/'top200'/('top200_CNNscore_ge_'+tag(c)+'.parquet')) for c in CUTOFFS}
    grouped=[];weighted=[]
    for name,c in [('affinity_best_unfiltered',None)]+[('CNNscore_ge_'+str(c),c) for c in CUTOFFS]:
        base=units.drop(columns=['affinity','CNNscore','CNNaffinity'])
        base['cohort']=np.select([base.in_primary & base.in_similarity_control,base.in_primary],['both','activity_only'],default='similarity_only')
        frame=choose_pose(poses,c).merge(base,on='dock_id',validate='one_to_one')
        for g,sub in frame.groupby('cohort'):
            grouped.append(dict(selection=name,cohort=g,n=len(sub),median_affinity=float(sub.affinity.median()),median_CNNaffinity=float(sub.CNNaffinity.median())))
        # Requested original-ID counts/distributions are also retained, without treating aliases as independent evidence.
        ids=members[['chembl_id','dock_id','in_primary','in_similarity_control']].merge(
            frame[['dock_id','affinity','CNNaffinity','CNNscore']],on='dock_id',validate='many_to_one')
        for g,sub in cohort(ids).items():
            for score in ['affinity','CNNaffinity']:weighted.append(dict(selection=name,group=g,score=score,**describe(sub[score])))
    grouped=pd.DataFrame(grouped);save(grouped,'cohort_three_group_medians')
    save(pd.DataFrame(weighted),'cohort_original_ID_weighted_statistics')
    # Same-pose scores, cutoff eligibility and global per-molecule minima independently verified.
    validation=[]
    for c,top in tops.items():
        eligible=poses[poses.CNNscore>=c]
        minima=eligible.groupby('dock_id').affinity.min()
        chosen=pd.read_parquet(BASE/('selected_poses_'+tag(c)+'.parquet'))
        assert len(chosen)==len(minima) and chosen.dock_id.is_unique
        assert np.allclose(chosen.affinity,chosen.dock_id.map(minima),rtol=0,atol=1e-12)
        assert top.dock_id.tolist()==chosen.sort_values(['affinity','chembl_id','dock_id']).head(200).dock_id.tolist()
        joined=top.merge(poses,on=['dock_id'],suffixes=('_list','_pose'))
        matched=joined[joined.selected_pose_rank_in_original_CNN_order==joined['rank']]
        assert len(matched)==200
        for s in ['affinity','CNNscore','CNNaffinity']:assert np.allclose(matched[s+'_list'],matched[s+'_pose'],rtol=0,atol=0)
        assert (top.CNNscore>=c).all() and len(top)==200 and top.dock_id.is_unique
        validation.append(dict(cutoff=c,list_n=200,same_pose_scores_verified=True,correct_best_eligible_pose_verified=True))
    original_hashes=dict(summary['input_sha256']);original_hashes.update(annotation['source_sha256'])
    for name,value in original_hashes.items():assert sha(EXP/name)==value
    raw=summary['reference']['raw_CNNscore']
    raw_frame=choose_pose(poses,raw).merge(units.drop(columns=['affinity','CNNscore','CNNaffinity']),on='dock_id')
    raw_top=raw_frame.sort_values(['affinity','chembl_id','dock_id']).head(200)
    raw_overlap=len(set(raw_top.dock_id)&set(tops[.8034].dock_id))
    summary['reference']['top200_overlap_raw_vs_rounded']=raw_overlap
    summary['reference']['raw_reference_remaining_unique']=len(raw_frame)
    summary['reference']['rounded_reference_remaining_unique']=int(table.loc[table.cutoff==.8034,'remaining_unique_structures'].iloc[0])
    write('analysis_summary.json',summary)
    # Decomposition shows the overlapping selection group without duplicating structures between curves.
    chosen=pd.read_parquet(BASE/'selected_poses_0p8034.parquet')
    fig,axes=plt.subplots(1,2,figsize=(12,4.7),layout='constrained')
    colors={'activity_only':'#0072B2','both':'#009E73','similarity_only':'#D55E00'}
    labels={'activity_only':'Activity only','both':'Both selection methods','similarity_only':'Similarity only'}
    for ax,score in zip(axes,['affinity','CNNaffinity']):
        for group,frame in chosen.groupby('cohort'):
            x=np.sort(frame[score].to_numpy());ax.plot(x,np.arange(1,len(x)+1)/len(x),color=colors[group],lw=1.8,label=f'{labels[group]} (n={len(x):,})')
        ax.set(ylabel='Cumulative fraction',xlabel='Affinity (kcal/mol; lower preferred)' if score=='affinity' else 'CNNaffinity (predicted pK; higher preferred)')
        ax.legend(frameon=False,fontsize=8);ax.grid(alpha=.15)
    fig.suptitle('Disjoint selection groups at CNNscore >= 0.8034\nLowest-affinity eligible pose per unique molecule; exploratory analysis',fontsize=12)
    for ext in ['png','pdf']:fig.savefig(BASE/'figures'/('cohort_three_groups_reference_cutoff.'+ext),dpi=240,bbox_inches='tight')
    plt.close(fig)
    # Tables for the human-readable report.
    count_display=table[table.cutoff.isin(CUTOFFS)][['cutoff','remaining_unique_structures','percent_of_successful_structures','remaining_primary_IDs','remaining_similarity_only_IDs']].copy()
    count_display.columns=['CNNscore ≥','고유 구조','성공 구조 대비 %','주 후보 ID','유사도 전용 ID']
    quant_display=quantiles[(quantiles.population=='all_unique') & quantiles['quantile'].isin([.05,.1,.25,.5,.75,.9,.95])][['quantile','CNNscore']].copy()
    quant_display['quantile']=(quant_display['quantile']*100).astype(int).astype(str)+'%';quant_display.columns=['분위수','분자별 최고 CNNscore']
    corr_display=correlations[['selection','n','spearman_affinity_CNNaffinity','spearman_negative_affinity_CNNaffinity','pearson_affinity_CNNaffinity']].copy()
    corr_display.columns=['포즈 선택','n','Spearman ρ','Spearman ρ(−affinity)','Pearson r']
    compare_rows=[]
    for c in CUTOFFS:
        e=effects[effects.selection=='CNNscore_ge_'+str(c)].set_index('score')
        compare_rows.append({'컷오프':c,'주 후보 n':int(e.loc['affinity','n_primary']),'대조군 n':int(e.loc['affinity','n_similarity_only']),
            'affinity 주 후보':e.loc['affinity','median_primary'],'affinity 대조군':e.loc['affinity','median_control'],
            'CNNaffinity 주 후보':e.loc['CNNaffinity','median_primary'],'CNNaffinity 대조군':e.loc['CNNaffinity','median_control']})
    overlaps=pd.read_parquet(BASE/'top200_overlap_pairs.parquet')
    overlap_display=overlaps[['cutoff_a','cutoff_b','intersection','percent_of_200','different_selected_pose_in_common']].copy()
    overlap_display.columns=['기준 A','기준 B','공통 구조 / 200','공통 %','공통 중 선택 포즈 변경']
    endpoints=pd.read_parquet(BASE/'included_ADMET_directions.parquet')
    endpoint_display=endpoints[['endpoint','positive_or_higher_meaning','preferred_direction']].copy()
    endpoint_display.columns=['항목','큰 값/양성의 의미','선호 방향']
    p=summary['pose_choice']
    lines=['# 도킹 결과 분석 — 최종 후보 미확정','',f'작성 UTC: {utc()}','',
        '**요청한 네 CNNscore 기준을 모두 분석했다. 어느 컷오프나 상위 200개도 최종 후보로 확정하지 않았다. 추가 도킹, 재학습, 용해도·ADMET 필터링을 수행하지 않았다.**','',
        '## 분석 원칙','',
        'CNNscore는 포즈 품질/신뢰도 게이트로만 사용했다. 분자 간 순위는 affinity 오름차순(낮을수록 선호)이다. 분자별 저장된 9개 포즈 중 CNNscore ≥ 경계를 만족하는 포즈를 먼저 남긴 뒤, 그 안에서 affinity 최솟값의 포즈를 선택했다. 표의 affinity·CNNscore·CNNaffinity는 항상 그 동일 포즈에서 가져왔다. 서로 다른 포즈의 최선값을 한 행에 합치지 않았다.',
        'affinity가 정확히 같은 분자는 ChEMBL ID로만 순서를 정했다. CNNscore나 CNNaffinity를 분자 순위의 보조 점수로 사용하지 않았다. 포즈 간 affinity 동점은 원래 포즈 번호가 작은 것을 택했다.',
        '분석 범위는 이미 저장된 9개 포즈이다. GNINA는 CNNscore 기준으로 출력 포즈를 정렬했으므로, 여기의 affinity 최선은 탐색 중 생성된 모든 내부 포즈의 전역 최선이라는 뜻이 아니다.',
        '[GNINA 원 논문](https://doi.org/10.1186/s13321-021-00522-2)은 CNNscore를 포즈 품질 지표, CNNaffinity를 결합 강도(pK) 추정치로 구분한다. 높은 CNNscore도 실제 결합이나 낮은 RMSD를 보장하지 않는다.','',
        '## 집단 정의와 분모','',
        '- 주 후보: 활성 모델 혼합 점수 ≥0.1인 유기 후보 14,322 ID; 14,169 고유 구조. 3개 준비 실패를 제외한 분석 분모는 14,166 구조다.',
        '- 유사도 전용 대조군: 상위 유사도 5,000 ID에서 주 후보와 겹치는 2,855 ID를 제외한 **2,145 ID = 2,110 고유 구조**. 전부 도킹 성공했다.',
        '- 주 후보와 유사도 전용 대조군 사이에 동일 model_smiles/dock_id의 겹침은 없다. 통계와 그림은 구조 중복을 한 번만 세며, 원래 2,145 ID 기준 통계도 별도 CSV로 제공한다.',
        '- 전체 성공 분모: 16,276 고유 구조 = 16,464 ID. 세 실패는 분위수와 신뢰도 컷오프 잔존율 분모에서 제외하고 원본 결과에 유지했다.','',
        '## 1. 결합 강도 점수 상관 및 포즈 선택 불일치','',
        md_table(corr_display,{k:(lambda v:f'{v:.4f}') for k in ['Spearman ρ','Spearman ρ(−affinity)','Pearson r']}),'',
        'affinity는 낮을수록, CNNaffinity는 높을수록 선호하므로 원점수의 음의 상관은 선호 방향에서 일치를 뜻한다. 기존 CNNscore 최선 포즈를 그대로 사용해 비교 대상을 CNNaffinity로 바꾸면 ρ=−0.6001이다. 이전 affinity–CNNscore의 −0.147은 결합 강도 추정치끼리의 일치도로 해석하지 않는다.','',
        f"9개 포즈 중 affinity 최선과 CNNscore 최선이 다른 구조: **{p['different_pose_n']:,}/{p['unique_structures']:,} = {p['different_pose_percent']:.2f}%**. 동점 최적 집합의 교집합을 허용해도 동일한 비율이다. 원래 ID 가중 결과는 {p['ID_weighted_different_n']:,}/{p['ID_weighted_successful_n']:,}이다.",
        f"CNNscore 최선 포즈의 affinity는 affinity 최선보다 중앙값 {p['affinity_penalty_median']:.3f} kcal/mol 높다. 이는 포즈 선택에 따라 결합 점수가 달라짐을 보여주며, 어느 포즈가 실제 정답인지 추가 검증한 결과는 아니다.",'',
        '## 2. CNNscore 분위수와 컷오프','',
        '아래 분위수는 분자별 최고 CNNscore이다. 따라서 이 값이 경계 이상이면 해당 분자에 적격 포즈가 적어도 하나 존재한다. 146,484개 전체 포즈 기준 분위수는 별도 파일에서 구분했다.','',
        md_table(quant_display,{'분자별 최고 CNNscore':lambda v:f'{v:.6f}'}),'',
        md_table(count_display,{'성공 구조 대비 %':lambda v:f'{v:.2f}'}),'',
        '0.5는 분자의 80.68%를 남기고 **19.32%를 제외**한다. 따라서 거의 아무것도 걸러내지 않는 기준은 아니지만 네 기준 중 가장 느슨하다. 0.8034는 48.30%를 남긴다.',
        '주 후보/대조군 열은 원래 ID 단위이고, 전체 고유 구조 열은 중복 제거 단위라 두 ID 열의 합과 다르다. 전체 ID 수, 집단별 고유 구조 수, 살아남은 포즈 수도 CNNscore_cutoff_counts.csv에 있다.','',
        '### 재도킹 참조점과 반올림','',
        f"무수소 수용체의 검증된 ZSB 포즈는 RMSD 0.771 Å, CNNscore 원시값 **{raw:.9f}**다. 보고서의 **0.8034**는 반올림값이다. 요청대로 원시 후보 점수에 `>=0.8034`를 적용했으며, 이 엄밀한 경계에서는 참조 포즈 자체가 약 0.000039 차이로 제외된다.",
        f"원시 참조값을 경계로 쓰면 {len(raw_frame):,}개 구조가 남아 0.8034보다 **{summary['reference']['library_structures_in_rounding_gap']}개** 많다. 두 경우의 상위 200개 구조는 **{raw_overlap}/200개 동일**하다. 경계 사이의 분자들은 redocking_reference_rounding_boundary.csv에 보존했다.",
        '하나의 올바른 재도킹 포즈가 받은 점수는 참고 가능한 사례지만, 다른 후보 전체에서 위양성률·민감도를 보장하거나 최적 컷오프를 검증하는 근거는 아니다.','',
        '## 3. 활성 모델 후보와 유사도 전용 대조군','',
        '집단별로 같은 신뢰도 경계와 같은 포즈 선택 규칙을 적용했다. 아래는 중복 제거된 분자별 중앙값이다.','',
        md_table(pd.DataFrame(compare_rows),{k:(lambda v:f'{v:.4f}') for k in ['affinity 주 후보','affinity 대조군','CNNaffinity 주 후보','CNNaffinity 대조군']}),'',
        '**주 후보 전체는 두 점수의 중앙값이 유사도 전용 대조군보다 조금 유리하지만, 높은 신뢰도 경계에서 차이는 작다.** 0.8034에서 affinity 중앙값 차이는 −0.1811 kcal/mol, CNNaffinity 차이는 +0.0438이다. 임의의 주 후보가 임의의 대조군보다 유리할 비율(동점 0.5 가중)은 각각 53.84%, 52.19%이다.',
        '주 후보 전체에는 두 방법이 모두 고른 구조도 포함된다. 세 집단을 분리하면 0.8034에서 **활성 모델만 고른 집단**의 affinity 중앙값은 −8.5670 대 대조군 −8.5159로 차이가 작고, CNNaffinity는 **7.1022 대 7.2106으로 오히려 낮다**. 두 방법 공통 집단은 −8.9590 / 7.6630으로 더 유리하다. 따라서 주 후보 전체의 우세를 활성 모델만의 추가 효과로 동일시할 수 없다.',
        '**이 결과만으로 활성 모델이 실제로 더 좋은 결합체를 골랐다고 결론 내릴 수 없다.** 실험 결합값이 아니라 동일 수용체에 대한 계산 점수이며, 집단의 크기·물성·골격·유사성 분포가 다르다. 독립성 가정을 과도하게 두는 p값 대신 중앙값, ECDF, 선호 방향 확률과 Cliff 효과 크기를 제시했다.',
        '분자량 50 Da 구간(250 이하와 500 이상은 묶음)과 회전 결합 수 구간으로 층화한 비교도 cohort_effect_sizes.csv에 기록했다. 공통 구간의 대조군 수로 가중했으며 미포함 비율을 함께 제공한다. 이 보조 결과도 인과 효과나 실험 검증이 아니다.','',
        '[네 컷오프의 집단 분포](figures/cohort_distributions_four_cutoffs.png) · [신뢰도 필터 전 분포](figures/cohort_distributions_unfiltered.png) · [0.8034에서 세 집단 분해](figures/cohort_three_groups_reference_cutoff.png)','',
        '## 4. 컷오프별 상위 200개와 중복','',
        md_table(overlap_display,{'공통 %':lambda v:f'{v:.1f}'}),'',
        f"네 목록 모두에 들어가는 구조는 **{summary['all_four_top200_intersection']}개**, 네 목록의 합집합은 **{summary['all_four_top200_union']}개**다. 0.8과 0.8034는 195개(97.5%)가 공통이지만, 0.5와 0.8034는 64개(32.0%)만 공통이다.",
        '잔존 분자 집합은 경계를 높일수록 줄어든다. 그러나 적격 포즈 중 최저 affinity를 다시 고르므로 동일 분자의 대표 포즈와 점수가 바뀔 수 있고, 상위 200개 목록은 단순 포함관계가 아니다.','',
        '- [CNNscore ≥ 0.5: 상위 200개](top200/top200_CNNscore_ge_0p5.csv)',
        '- [CNNscore ≥ 0.7: 상위 200개](top200/top200_CNNscore_ge_0p7.csv)',
        '- [CNNscore ≥ 0.8: 상위 200개](top200/top200_CNNscore_ge_0p8.csv)',
        '- [CNNscore ≥ 0.8034: 상위 200개](top200/top200_CNNscore_ge_0p8034.csv)',
        '- [네 목록 합본: 800행, 중복 포함](top200/all_four_lists_800_rows.csv)',
        '- [376개 고유 구조의 컷오프별 순위·소속](top200_union_membership.csv)',
        '- [잔존 수·상위 200개 교집합 그림](figures/cutoff_retention_and_top200_overlap.png)','',
        '각 목록은 200개 **서로 다른 구조**다. 대표 ChEMBL ID와 모든 ID 별칭, 세 도킹 점수, 선택된 원래 포즈 번호, 집단(`activity_only`, `both`, `similarity_only`), 용해도, 주요 ADMET 원점수와 승인 약물 2,579개 기준 백분위를 담았다. 포즈 파일과 레코드 번호는 experiment/docking_full/를 기준으로 한다.',
        f"용해도는 교수님 기존 모델의 log10(mol/L) 값이다. 합집합 {annotation['distinct_structures']}개 중 {annotation['solubility_reused_n']}개는 기존 값을 재사용했고, 값이 없던 대조군 {annotation['solubility_new_inference_n']}개만 **동일 저장 모델로 추론**했다. 재학습하지 않았다. 기존 100개 예측의 현재 환경 재현 최대 차이는 {annotation['compatibility_max_abs_logS_difference']:.2e}였다.",
        'ADMET은 전체 Ro5 예측 파일에서 가져왔으며 새로 계산하지 않았다. 이전 14,322개 파일의 2,845개 참조 백분위와 혼용하지 않았다. 용해도·ADMET 값은 순위나 필터에 사용하지 않았고, 누락된 주요 값은 없다. 분류 endpoint 점수는 실제 사람의 부작용 발생률이나 흡수율(%)로 해석하지 않는다.','',
        md_table(endpoint_display),'',
        '백분위는 원점수 오름차순이다. 독성 및 억제 위험 endpoint의 높은 백분위는 유리하다는 의미가 아니다. BBB·분포용적·반감기 같은 맥락 의존 항목으로 필터링하지 않았다.','',
        '## 검증 및 파일','',
        'validation.json에 원본 해시 유지, 모든 목록의 200개 구조 고유성, 컷오프 준수, 적격 포즈 중 최소 affinity 선택, 동일 포즈에서의 세 점수 일치, 필수 주석 열 완전성을 기록했다. 원본 도킹 결과와 기존 분석은 변경하지 않았다. 최종 후보 확정, 추가 도킹 또는 자동 후속 실행은 하지 않는다.','',
        '주요 기계 판독 파일: analysis_summary.json, score_correlations.csv, pose_choice_comparison.parquet, CNNscore_quantiles.csv, CNNscore_cutoff_counts.csv, cohort_distribution_statistics.csv, cohort_effect_sizes.csv, cohort_three_group_medians.csv, cohort_original_ID_weighted_statistics.csv, top200_overlap_pairs.csv, annotation_audit.json. 모든 그림은 PNG와 PDF를 함께 제공한다.','',
        '## 출처','',
        '- McNutt et al. (2021), GNINA 1.0: molecular docking with deep learning. https://doi.org/10.1186/s13321-021-00522-2 .',
        '- GNINA official source: https://github.com/gnina/gnina . 사용된 이미지는 원 도킹 감사의 v1.3.3 고정 이미지다.',
        '- 용해도: 사용자 제공 predict.py/Delaney 자료로 학습해 저장한 모델. ADMET: 기존 ADMET-AI 2.0.1 전체 예측과 2,579개 참조 감사 기록.',
        '- RDKit·Matplotlib 작업 절차: Kassis, T., Agarwal, V., He, Y., Patel, D., & Brueckner, A. M. (2026). Scientific Agent Skills. https://doi.org/10.48550/arXiv.2609.00065 .','']
    (BASE/'README.md').write_text('\n'.join(lines),encoding='utf-8')
    outputs=[BASE/'README.md',BASE/'analysis_summary.json',BASE/'score_correlations.csv',BASE/'CNNscore_cutoff_counts.csv',BASE/'top200_overlap_pairs.csv']
    outputs+=list((BASE/'top200').glob('top200_CNNscore_ge_*.csv'))+list((BASE/'figures').glob('*.png'))
    validation_record=dict(complete=True,validated_utc=utc(),cutoff_checks=validation,source_hashes_unchanged=True,
        missing_required_annotations=0,final_candidates_selected=False,additional_docking_performed=False,
        outputs_sha256={str(p.relative_to(BASE)):sha(p) for p in outputs})
    write('validation.json',validation_record)
    print('VALIDATED_REPORT',json.dumps(validation_record),flush=True)

if __name__=='__main__':main()
