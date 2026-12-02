"""Mixed MLP remains primary; summarize WT cross-check without choosing a cutoff."""
from pathlib import Path
import json,hashlib,datetime,re,time
import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
from scipy.stats import pearsonr,spearmanr
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm

BASE=Path(__file__).resolve().parent
SOURCE=BASE/'full_ro5_screen/ro5_activity_scores.parquet'
OUT=BASE/'score_agreement';OUT.mkdir(exist_ok=True)
PRIMARY='jh2_mixed_classifier_score';SECONDARY='jh2_wt_classifier_score'
THRESHOLDS=[.0001,.001,.005,.01,.02,.05,.1,.2,.3,.4,.5,.6,.7,.8,.9,.95,.99,.999]
DISPLAY=[.1,.5,.9,.99]

def sha(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as f:
        for b in iter(lambda:f.read(4*1024*1024),b''):h.update(b)
    return h.hexdigest()
def write(path,obj):
    Path(path).write_text(json.dumps(obj,indent=2,ensure_ascii=False,allow_nan=False),encoding='utf-8')
def joint(x,y,tx,ty):
    px=x>=tx;py=y>=ty
    both=int(np.count_nonzero(px&py));xonly=int(np.count_nonzero(px&~py));yonly=int(np.count_nonzero(~px&py));neither=len(x)-both-xonly-yonly
    assert both+xonly+yonly+neither==len(x)
    return dict(mixed_threshold=float(tx),WT_threshold=float(ty),comparison='>=',both_pass=both,
        mixed_only=xonly,WT_only=yonly,exactly_one_pass=xonly+yonly,neither_pass=neither,
        mixed_pass=both+xonly,WT_pass=both+yonly,union_pass=both+xonly+yonly,
        WT_confirmed_fraction_of_mixed_pass=both/(both+xonly) if both+xonly else None,
        Jaccard_of_pass_sets=both/(both+xonly+yonly) if both+xonly+yonly else None,total_rows=len(x))

def main():
    start=time.perf_counter();file=pq.ParquetFile(SOURCE);n=file.metadata.num_rows
    assert n==2501912
    # Read only two score columns, in bounded batches. Their complete numeric arrays
    # require ~19.1 MiB, not the multi-gigabyte molecular feature matrix.
    x=np.empty(n,dtype=np.float64);y=np.empty(n,dtype=np.float64);offset=0
    for b in file.iter_batches(batch_size=50000,columns=[PRIMARY,SECONDARY]):
        size=b.num_rows;x[offset:offset+size]=b.column(0).to_numpy();y[offset:offset+size]=b.column(1).to_numpy();offset+=size
    assert offset==n and np.isfinite(x).all() and np.isfinite(y).all()
    assert np.all((x>=0)&(x<=1)) and np.all((y>=0)&(y<=1))
    digest=sha(SOURCE);old=json.loads((BASE/'full_ro5_screen/completion_audit.json').read_text(encoding='utf-8'))
    assert digest==old['final_parquet_sha256']
    # Full-population correlations, not a random display sample. scipy handles tied ranks.
    pearson=float(pearsonr(x,y).statistic);spearman=float(spearmanr(x,y).statistic)
    positive=(x>0)&(y>0);lx=np.log10(x[positive]);ly=np.log10(y[positive])
    logpearson=float(pearsonr(lx,ly).statistic)
    correlations=dict(n=n,Pearson_r=pearson,Spearman_rho=spearman,log10_score_Pearson_r=logpearson,
        log10_rows=int(positive.sum()),zero_or_nonpositive_pairs=int((~positive).sum()),
        WT_score_greater_than_mixed_n=int((y>x).sum()),WT_score_equal_to_mixed_n=int((y==x).sum()),
        WT_score_less_than_mixed_n=int((y<x).sum()),mean_mixed=float(x.mean()),mean_WT=float(y.mean()),
        median_mixed=float(np.median(x)),median_WT=float(np.median(y)),
        population='All 2,501,912 Ro5-pass scored molecules; no subsampling',
        interpretation='Shared labels, structures and Morgan features; correlation does not establish independent biological confirmation')
    same=[joint(x,y,t,t) for t in THRESHOLDS]
    # Both cutoffs may later be chosen separately because score distributions differ.
    grid=[joint(x,y,tx,ty) for tx in DISPLAY for ty in DISPLAY]
    pq.write_table(pa.Table.from_pylist(same),OUT/'same_threshold_counts.parquet',compression='zstd')
    pq.write_table(pa.Table.from_pylist(grid),OUT/'mixed_WT_threshold_grid.parquet',compression='zstd')
    write(OUT/'correlations.json',correlations);write(OUT/'same_threshold_counts.json',same)
    # Cross-check marginal counts against the previously produced independent threshold table.
    previous=pq.read_table(BASE/'full_ro5_screen/threshold_counts.parquet').to_pylist()
    marginals={(r['metric'],r['threshold']):r['molecules'] for r in previous}
    for row in same:
        assert row['mixed_pass']==marginals[(PRIMARY,row['mixed_threshold'])]
        assert row['WT_pass']==marginals[(SECONDARY,row['WT_threshold'])]
    # Entire-population binned joint distribution; two views avoid concealing the low-score mass.
    raw_edges=np.linspace(0,1,201);raw_hist,_,_=np.histogram2d(x,y,bins=(raw_edges,raw_edges))
    lo=float(np.floor(min(lx.min(),ly.min())));log_edges=np.linspace(lo,0,201)
    log_hist,_,_=np.histogram2d(lx,ly,bins=(log_edges,log_edges))
    assert int(raw_hist.sum())==n and int(log_hist.sum())==positive.sum()
    bins=[]
    for view,h,edges in [('raw_scores',raw_hist,raw_edges),('log10_scores',log_hist,log_edges)]:
        for i,j in zip(*np.nonzero(h)):
            bins.append(dict(view=view,mixed_left=float(edges[i]),mixed_right=float(edges[i+1]),
                WT_bottom=float(edges[j]),WT_top=float(edges[j+1]),molecules=int(h[i,j])))
    pq.write_table(pa.Table.from_pylist(bins),OUT/'joint_density_bins.parquet',compression='zstd')
    plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})
    fig,axes=plt.subplots(1,2,figsize=(12,5),layout='constrained')
    for ax,h,edges,title in [(axes[0],raw_hist,raw_edges,'Original score scale'),(axes[1],log_hist,log_edges,'Log10 score scale')]:
        mesh=ax.pcolormesh(edges,edges,np.ma.masked_equal(h.T,0),cmap='viridis',norm=LogNorm(vmin=1,vmax=max(raw_hist.max(),log_hist.max())),rasterized=True)
        ax.plot([edges[0],edges[-1]],[edges[0],edges[-1]],color='#E58424',linestyle='--',linewidth=1.1,label='Equal scores')
        ax.set_aspect('equal',adjustable='box');ax.set(title=title,xlabel='Mixed MLP (primary)'+(' — log10' if edges[0]<0 else ''),
            ylabel='WT MLP (cross-check)'+(' — log10' if edges[0]<0 else ''));ax.legend(loc='upper left',frameon=True,fontsize=8)
    fig.colorbar(mesh,ax=axes,label='Molecules per bin (log color scale)',shrink=.85)
    fig.suptitle(f'All {n:,} Ro5-pass molecules | Pearson r = {pearson:.4f} | Spearman rho = {spearman:.4f}',fontsize=12)
    fig.savefig(OUT/'mixed_WT_correlation.png',dpi=300);fig.savefig(OUT/'mixed_WT_correlation.pdf');plt.close(fig)
    display=[row for row in same if row['mixed_threshold'] in DISPLAY]
    fig,ax=plt.subplots(figsize=(9,4.8),layout='constrained');pos=np.arange(len(display));width=.25
    for shift,key,label,color in [(-width,'both_pass','Both pass','#2C7FB8'),(0,'mixed_only','Mixed only','#D9822B'),(width,'WT_only','WT only','#7356A1')]:
        heights=[row[key] for row in display];bars=ax.bar(pos+shift,heights,width,label=label,color=color)
        ax.bar_label(bars,labels=[f'{v:,}' for v in heights],padding=3,fontsize=8)
    ax.set_xticks(pos,[f'{r["mixed_threshold"]:g}' for r in display]);ax.set_yscale('log')
    ax.set(xlabel='Same threshold applied to both scores (>=)',ylabel='Molecules (log scale)',title='Threshold cross-check; no cutoff selected')
    ax.legend(frameon=False);ax.margins(y=.18);fig.savefig(OUT/'threshold_crosscheck.png',dpi=300);fig.savefig(OUT/'threshold_crosscheck.pdf');plt.close(fig)
    policy=dict(updated_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),
        primary_model='JH2_mixed_classifier_production_MLP',primary_score_column=PRIMARY,
        cross_check_model='JH2_WT_classifier_production_MLP',cross_check_score_column=SECONDARY,
        basis='Explicit user instruction: keep mixed MLP primary, use WT for cross-check',
        selected_primary_threshold=None,selected_cross_check_threshold=None,
        thresholds_reported=DISPLAY,threshold_comparison='>=',
        action_for_mixed_only='Primary-score pass with WT disagreement; flag for review, do not silently discard',
        action_for_WT_only='Does not pass primary cutoff; WT alone does not override primary ranking',
        ranking_score_remains=PRIMARY,source_parquet='full_ro5_screen/ro5_activity_scores.parquet',
        source_sha256=digest,no_model_retraining=True,no_full_screen_rescoring=True)
    write(BASE/'screening_policy.json',policy)
    verification=dict(source_sha256_verified=True,all_rows_used=n,no_missing_scores=True,
        all_cross_tab_totals_equal_population=True,marginal_counts_match_previous_threshold_table=True,
        full_population_histogram_count_verified=True,seconds=time.perf_counter()-start)
    write(OUT/'verification_audit.json',verification)
    table=['| 동일 임계값 ≥ | 둘 다 통과 | 혼합만 | WT만 | 한쪽만 합계 | 둘 다 미통과 | 혼합 통과 중 WT 확인 |',
           '|---|---:|---:|---:|---:|---:|---:|']
    for r in display:
        table.append(f"| {r['mixed_threshold']:g} | {r['both_pass']:,} | {r['mixed_only']:,} | {r['WT_only']:,} | {r['exactly_one_pass']:,} | {r['neither_pass']:,} | {100*r['WT_confirmed_fraction_of_mixed_pass']:.2f}% |")
    text=f'''# 혼합 MLP 주 점수와 WT 교차 확인

사용자 결정에 따라 **혼합 JH2 MLP를 주 점수**, **WT MLP를 교차 확인용**으로 유지한다. 이전 독립 AUC 비교에서 WT가 수치상 높았다는 관측은 보존하지만 그 조건부 추천을 현재 사용자 선택보다 우선하지 않는다. 현재 정책의 기준 파일은 상위 `screening_policy.json`이다.

기존 `full_ro5_screen/ro5_activity_scores.parquet`의 **{n:,}행 전체**에서 두 점수 컬럼만 읽었다. 재학습·재채점은 하지 않았고, 원본 Parquet 해시도 확인했다. 점수 두 컬럼의 전체 float64 배열은 약38.2MiB이며 분자 특징 행렬을 읽지 않았다.

## 임계값별 교차 집계

확정한 임계값이 아직 없어 기존 표에 사용했던 **0.1,0.5,0.9,0.99**를 같은 값으로 두 모델에 적용했다. ‘통과’는 **점수 ≥ 임계값**, 미통과는 `<`다. 이 표는 임계값의 자동 선택을 의미하지 않는다.

{chr(10).join(table)}

`same_threshold_counts.parquet` 및 JSON에는18개 동일 임계값의 상세 교차 집계가 있다. `mixed_WT_threshold_grid.parquet`는 주/WT 임계값을 각각0.1/0.5/0.9/0.99로 다르게 설정하는16가지 조합을 담는다. 각 행에서 네 범주의 합이 전체 행 수와 같은지, 혼합/WT 각각의 통과 건수가 이전 `threshold_counts.parquet`와 일치하는지 확인했다.

혼합만 통과한 분자는 **주 점수 기준 통과이지만 WT와 불일치하는 검토 대상**이다. 사용자에게서 WT도 필수 통과하라는 지시는 없으므로 자동 탈락시키지 않았다. WT만 통과한 분자는 주 점수 임계값에는 미달하며 WT 점수가 주 순위를 대체하지 않는다. 두 모델의 점수 분포가 다르고 확률 보정되지 않았으므로 같은 수치 컷오프가 동일한 생물학적 강도를 뜻하지 않는다.

## 전체 상관관계

- 원점수 Pearson **r = {pearson:.6f}**
- Spearman 순위 상관 **ρ = {spearman:.6f}** (동률은 평균 순위)
- log10 점수의 Pearson **r = {logpearson:.6f}** (양수 점수쌍 {int(positive.sum()):,}개)
- 혼합 점수 중앙값 **{np.median(x):.8f}**, WT 점수 중앙값 **{np.median(y):.8f}**
- WT 점수가 더 높은 분자 **{int((y>x).sum()):,}개 ({100*float((y>x).mean()):.2f}%)**

상관계수는 표본을 뽑지 않고 전체250만 행으로 계산했다. 상관 그림도 전체 행의2차원 bin 집계이며 무작위 산점도 표본이 아니다. 왼쪽은 원점수, 오른쪽은 낮은 점수의 분포를 볼 수 있는log10 축이며 색은bin별 분자 수의 로그 척도다. 주황색 점선은 두 점수가 같은 선이다. log10 상관계수는 변환된 점수의 관계이므로 원점수 Pearson과 구분한다.

두 모델은 같은 특징·상당 부분 같은 학습 자료를 사용하므로 높은 상관이나 동시 통과는 **독립적인 생물학적 검증이 아니다.** WT와의 일치 여부를 보조 점검 정보로 사용하며, 원래의 가정 비활성·변이 미기재·새 골격 일반화 한계도 유지된다. 전체 모집단의 기술 통계이므로 p-value를 성능 근거로 제시하지 않았다.

## 결과 파일

- `correlations.json`: 전체 상관계수 및 분포 비교
- `same_threshold_counts.parquet`, `same_threshold_counts.json`: 동일 임계값 교차표
- `mixed_WT_threshold_grid.parquet`: 서로 다른 주/WT 컷오프 교차표
- `mixed_WT_correlation.png`, `.pdf`: 전체 점수 관계 그림
- `threshold_crosscheck.png`, `.pdf`: 주요 임계값별 교차 건수 그림
- `joint_density_bins.parquet`: 그림의2차원 bin 빈도
- `verification_audit.json`: 원본해시·행수·교차표 합계·기존 통과건수 대조

프로젝트 루트에서 `python experiment/activity_model/analyze_score_agreement.py`로 재현한다.
'''
    (OUT/'README.md').write_text(text,encoding='utf-8')
    # Preserve retrospective AUC observations, while making the user-selected policy authoritative.
    metricpath=BASE/'metrics.json';metrics=json.loads(metricpath.read_text(encoding='utf-8'))
    metrics['screening_policy']=policy
    metrics['score_agreement']=dict(report='score_agreement/README.md',correlations=correlations,same_threshold_summary=display)
    metrics['screening_recommendation']['current_user_selected_primary']=PRIMARY
    metrics['screening_recommendation']['current_user_selected_cross_check']=SECONDARY
    metrics['screening_recommendation']['current_basis']='Explicit user instruction; historical AUC-only recommendation does not override it'
    if 'model_state_review' in metrics:
        metrics['model_state_review']['decision']['current_user_selected_primary_score_column']=PRIMARY
        metrics['model_state_review']['decision']['current_user_selected_cross_check_score_column']=SECONDARY
    write(metricpath,metrics)
    reviewpath=BASE/'model_review/validation_metrics.json';review=json.loads(reviewpath.read_text(encoding='utf-8'))
    review['decision']['current_user_selected_primary_score_column']=PRIMARY
    review['decision']['current_user_selected_cross_check_score_column']=SECONDARY
    review['decision']['current_selection_basis']='Explicit later user instruction; retain prior numerical AUC comparison as historical observation'
    write(reviewpath,review)
    banner='''<!-- mixed-WT-user-policy -->
현재 사용자 선택: **혼합 MLP를 주 점수**, **WT MLP를 교차 확인용**으로 유지한다. 임계값은 아직 확정하지 않았다. 전체250만 개의 [임계값별 교차 집계·상관관계](score_agreement/README.md)와 `screening_policy.json`을 기준으로 한다. 이전 AUC만을 기준으로 한 WT 추천은 현재 사용 정책을 대체하지 않는다.
<!-- /mixed-WT-user-policy -->'''
    parent=BASE/'README.md';old=parent.read_text(encoding='utf-8')
    if '<!-- mixed-WT-user-policy -->' in old:old=re.sub(r'<!-- mixed-WT-user-policy -->.*?<!-- /mixed-WT-user-policy -->',lambda m:banner,old,flags=re.S)
    else:first,rest=old.split('\n',1);old=first+'\n\n'+banner+'\n'+rest
    parent.write_text(old,encoding='utf-8')
    reviewmd=BASE/'model_review/README.md';old=reviewmd.read_text(encoding='utf-8')
    note='''<!-- later-user-policy -->
후속 사용자 결정: 혼합 MLP 주 점수와 WT 교차 확인을 유지한다. 아래의 독립AUC 기준 WT 추천은 과거 조건부 비교이며 현재 선택이 아니다. [최신 교차 집계·상관관계](../score_agreement/README.md)를 참조한다.
<!-- /later-user-policy -->'''
    if '<!-- later-user-policy -->' in old:old=re.sub(r'<!-- later-user-policy -->.*?<!-- /later-user-policy -->',lambda m:note,old,flags=re.S)
    else:first,rest=old.split('\n',1);old=first+'\n\n'+note+'\n'+rest
    reviewmd.write_text(old,encoding='utf-8')
    print('CROSS_COUNTS',json.dumps(display),flush=True)
    print('CORRELATIONS',json.dumps(correlations),flush=True)

if __name__=='__main__':main()
