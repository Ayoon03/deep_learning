"""Assemble a single Parquet, verify full input coverage, and export distribution artifacts."""
import csv,json,hashlib,datetime,time,os
import re
from pathlib import Path
import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from screen_ro5_parquet import DEFAULT_OUTPUT as OUT,SOURCE,SCHEMA,atomic_json,sha

SCORES=['jh2_mixed_classifier_score','jh2_wt_classifier_score','max_tanimoto_jh2_447','max_tanimoto_jh2_unknown_2053']
def main():
    begin=time.perf_counter();state=json.loads((OUT/'checkpoint.json').read_text(encoding='utf-8'))
    assert state['complete'];expected=state['signature']['expected_rows']
    repair=json.loads((OUT/'repair_audit.json').read_text(encoding='utf-8'));assert repair['unresolved_rows']==0
    overrides={r['source_row_number']:r for r in pq.read_table(OUT/'repair_overrides.parquet').to_pylist()}
    final=OUT/'ro5_activity_scores.parquet';temp=OUT/'ro5_activity_scores.parquet.tmp'
    collected={key:[] for key in SCORES};total=0;last=0;digest=hashlib.sha256();statuses={};used_repairs=set()
    with pq.ParquetWriter(temp,SCHEMA,compression='zstd',compression_level=3) as writer:
        for b in state['batches']:
            part=OUT/'batches'/b['file'];assert sha(part)==b['sha256']
            table=pq.read_table(part)
            if b['errors']:
                rows=table.to_pylist()
                for i,row in enumerate(rows):
                    if row['status']=='error':
                        k=row['source_row_number'];assert k in overrides
                        rows[i]=overrides[k];used_repairs.add(k)
                table=pa.Table.from_pylist(rows,schema=SCHEMA)
            assert table.num_rows==b['rows']
            num=table['source_row_number'].to_numpy();assert num[0]>last and np.all(np.diff(num)>0);last=int(num[-1])
            ids=table['chembl_id'].to_pylist();digest.update(''.join(f'{int(r)}\t{i}\n' for r,i in zip(num,ids)).encode())
            for status in table['status'].to_pylist():
                assert status in ['ok','ok_charge_preserved'];statuses[status]=statuses.get(status,0)+1
            values={key:table[key].to_numpy() for key in SCORES}
            for key,arr in values.items():
                assert np.isfinite(arr).all() and np.all((arr>=0)&(arr<=1));collected[key].append(arr.copy())
            assert np.all(values[SCORES[3]]>=values[SCORES[2]])
            writer.write_table(table,row_group_size=10000);total+=table.num_rows
    assert total==expected and used_repairs==set(overrides)
    with temp.open('r+b') as f:os.fsync(f.fileno())
    os.replace(temp,final)
    source_hash=hashlib.sha256();source_count=0
    with SOURCE.open(encoding='utf-8-sig',newline='') as f:
        for row in csv.DictReader(f):
            if row['status']=='passed':
                source_hash.update(f"{row['row_number']}\t{row['id']}\n".encode());source_count+=1
    assert source_count==total and source_hash.hexdigest()==digest.hexdigest(),'Coverage/order mismatch'
    arrays={key:np.concatenate(chunks) for key,chunks in collected.items()};del collected
    bins=[];thresholds=[];summary={};qs=[0,.01,.05,.1,.25,.5,.75,.9,.95,.99,.995,.999,1.]
    for key,a in arrays.items():
        hist,edges=np.histogram(a,bins=np.linspace(0,1,1001));assert int(hist.sum())==total
        bins.extend(dict(metric=key,bin_left=float(lo),bin_right=float(hi),count=int(count)) for lo,hi,count in zip(edges[:-1],edges[1:],hist))
        cutoffs=[0,.0001,.001,.005,.01,.02,.05,.1,.2,.3,.4,.5,.6,.7,.8,.9,.95,.99,.999,1.]
        for cutoff in cutoffs:
            n=int(np.count_nonzero(a>=cutoff));thresholds.append(dict(metric=key,threshold=cutoff,comparison='>=',molecules=n,fraction=n/total))
        summary[key]=dict(n=len(a),mean=float(np.mean(a,dtype=np.float64)),std=float(np.std(a,dtype=np.float64)),
            minimum=float(a.min()),maximum=float(a.max()),zeros=int(np.count_nonzero(a==0)),ones=int(np.count_nonzero(a==1)),
            quantiles={str(q):float(v) for q,v in zip(qs,np.quantile(a,qs))})
    pq.write_table(pa.Table.from_pylist(bins),OUT/'histogram_bins.parquet',compression='zstd')
    pq.write_table(pa.Table.from_pylist(thresholds),OUT/'threshold_counts.parquet',compression='zstd')
    plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,'svg.fonttype':'none'})
    fig,ax=plt.subplots(2,2,figsize=(12,8),layout='constrained');colors=['#2878B5','#D45C37']
    for axes,key,title,color in zip(ax[0],SCORES[:2],['Mixed JH2 classifier','WT-only JH2 classifier'],colors):
        counts,edges=np.histogram(arrays[key],bins=np.linspace(0,1,101));axes.stairs(counts,edges,fill=True,color=color,alpha=.85)
        axes.set(title=title,xlabel='Model score (not calibrated probability)',ylabel='Molecules (log scale)',yscale='log',xlim=(0,1));axes.grid(axis='y',alpha=.2)
    for key,label,color in zip(SCORES[2:],['JH2 references (447)','JH2 + unknown references (2,053)'],colors):
        counts,edges=np.histogram(arrays[key],bins=np.linspace(0,1,101));ax[1,0].stairs(counts,edges,label=label,color=color,linewidth=1.7)
    ax[1,0].set(title='Maximum Morgan Tanimoto',xlabel='Tanimoto similarity',ylabel='Molecules',xlim=(0,1));ax[1,0].legend(frameon=False,fontsize=9)
    for key,label,color in zip(SCORES[:2],['Mixed','WT-only'],colors):
        log_scores=np.clip(np.log10(np.maximum(arrays[key].astype(np.float64),1e-12)),-12.,0.)
        counts,edges=np.histogram(log_scores,bins=np.linspace(-12,0,121));assert int(counts.sum())==total
        ax[1,1].stairs(counts,edges,label=label,color=color,linewidth=1.7)
    ax[1,1].set(title='Classifier scores on a log10 axis',xlabel='log10(score); values < 1e-12 shown at -12',ylabel='Molecules');ax[1,1].legend(frameon=False)
    fig.suptitle(f'ChEMBL 37 Ro5-pass molecules | N = {total:,}',fontsize=15)
    fig.savefig(OUT/'score_distributions.png',dpi=300);fig.savefig(OUT/'score_distributions.pdf');plt.close(fig)
    benchmark=json.loads((OUT/'benchmark_50000.json').read_text());runtime=json.loads((OUT/'runtime.json').read_text())
    audit=dict(complete=True,total_rows=total,score_complete_rows=total,missing_scores=0,status_counts=statuses,
        source_passed_rows=source_count,ordered_source_row_and_ID_sha256=digest.hexdigest(),full_coverage_verified=True,
        all_batch_hashes_verified=True,primary_le_secondary_similarity_all_rows=True,
        candidate_Morgan_calls=sum(b['candidate_Morgan_generation_calls'] for b in state['batches'])+repair['candidate_Morgan_calls'],
        Morgan_call_count_scope='Committed output batches plus exception overrides; excludes independent verification and the first uncommitted Windows flush retry',
        reference_count_primary=447,reference_count_combined=2053,reference_unique_count=2053,
        rows_per_full_batch=state['signature']['batch_size'],batches=len(state['batches']),
        sum_processing_batch_seconds=sum(b['wall_seconds'] for b in state['batches']),
        peak_process_tree_RSS_bytes=max(b['peak_process_tree_RSS_bytes'] for b in state['batches']),
        peak_cuda_allocated_bytes=max(b['peak_cuda_allocated_bytes'] for b in state['batches']),
        benchmark_estimated_total_seconds=benchmark['estimated_total_seconds'],
        final_parquet_bytes=final.stat().st_size,final_parquet_sha256=sha(final),GPU=runtime['GPU'],
        repaired_charge_preserving_rows=repair['repaired_rows'],
        feature_storage='No accumulated dense features; 50000x2048 uint8 bits + 50000x16 float32 properties in shared memory, discarded after each run',
        reporting_note='Distribution statistics read only four score columns (about 40 MB total), never all molecular features',
        summary_seconds=time.perf_counter()-begin,completed_utc=datetime.datetime.now(datetime.timezone.utc).isoformat())
    assert audit['candidate_Morgan_calls']==total,'Unexpected repeat candidate Morgan construction in scoring paths'
    atomic_json(OUT/'completion_audit.json',audit);atomic_json(OUT/'distribution_summary.json',summary)
    state['finalization']=dict(complete=True,final_score_complete_rows=total,final_missing_scores=0,
        raw_pass_exceptions=state['errors'],overrides_applied=len(overrides),file=final.name,sha256=audit['final_parquet_sha256'])
    atomic_json(OUT/'checkpoint.json',state)
    selected=[r for r in thresholds if r['metric']==SCORES[0] and r['threshold'] in [.01,.1,.5,.9,.99]]
    thresholdlines=['| 혼합 분류 점수 기준 | 분자 수 | 비율 |','|---|---:|---:|']
    for row in selected:thresholdlines.append(f"| ≥ {row['threshold']} | {row['molecules']:,} | {100*row['fraction']:.4f}% |")
    readme=f'''# Ro5 통과 전체 활성 점수 및 유사도

ChEMBL 37의 **{total:,}개** Ro5 통과·중복 제거 분자 전체를 계산했다. 원본 `experiment/screen_full/audit_full.csv`에서 `status == passed`인 행을 사용했다. 기존 규칙은 Ro5 위반 ≤1이며 PAINS를 추가 제외하지 않았다. source row 번호와 ChEMBL ID의 순서 해시를 대조해 원본 통과 행 전체가 정확히 한 번씩 포함됐음을 확인했다. 최종 점수 누락은 **0개**다.

## 결과 파일

- `ro5_activity_scores.parquet`: 전체 결과 단일 Parquet, **{final.stat().st_size/2**20:.1f} MiB**. 식별자·구조·원본 scaffold·모델 점수·유사도·상태만 저장하며 특징 벡터는 저장하지 않는다.
- `batches/part-*.parquet`: 5만 행 단위 원본 결과와 배치별 SHA-256/시간 sidecar. `checkpoint.json`에서 이어서 실행할 입력 바이트 위치와 완료 배치를 확인한다.
- `score_distributions.png`(300 dpi), `score_distributions.pdf`: 보고서용 분포 그림.
- `histogram_bins.parquet`: 0–1, 폭0.001인 각 점수/유사도 구간별 전체 빈도.
- `threshold_counts.parquet`: `>=` 임계값별 전체 분자 수와 비율. 상위 N개 선정이 아니라 점수 기준을 검토할 수 있다.
- `distribution_summary.json`: 평균·표준편차·분위수·최솟값·최댓값.
- `completion_audit.json`, `benchmark_50000.json`, `benchmark_verification.json`, `repair_audit.json`: 완결성·시간·메모리·독립 대조·예외 처리 기록.

## 컬럼

| 컬럼 | 의미 |
|---|---|
| source_row_number, chembl_id | 원본 행 번호와 ChEMBL ID |
| canonical_smiles, model_smiles | Ro5 입력 구조와 모델용 정규화 구조 |
| scaffold | 기존 Ro5 결과의 Bemis–Murcko scaffold. 대표 분자 선정용이며 비고리 분자는 `(acyclic)` |
| jh2_mixed_classifier_score | 양성447 + 가정 음성4500으로 전체 재학습한 MLP 점수 |
| jh2_wt_classifier_score | 변이체 제외 양성297 + 가정 음성4500으로 전체 재학습한 MLP 점수 |
| max_tanimoto_jh2_447 | 주 지표: JH2 447개에 대한 최대 Morgan Tanimoto |
| max_tanimoto_jh2_unknown_2053 | 보조 지표: JH2 447개 + 불명1606개, 총2053개에 대한 최대 Tanimoto |
| nearest_jh2_monomer_ids, nearest_combined_monomer_ids | 최대 유사도의 BindingDB 참조 분자 ID. 동률은 고정 참조 순서의 첫 번째 |
| nearest_combined_domain | 보조 지표의 최근접 참조가 JH2인지 unknown인지 |
| status, error | 성공 또는 전하 보존 예외 처리 상태 |

참조2053개는 모두 구조가 서로 다르다. 불명1606개를 추가한 유사도가 JH2 447개 유사도 이상인지 전체 행에서 확인했다. 불명 참조가 가까운 것은 **JH2 도메인 결합의 확인 근거가 아니다.** Tanimoto와 모델은 같은 Morgan 표현을 사용하므로 통계적으로 독립적인 증거로 보지 않는다. 라이브러리에 참조 분자 자체가 있을 경우 유사도1은 정상이며 검증 성능으로 해석하지 않는다.

## 배치 처리와 실측

분자당 Morgan 지문(radius2,2048bits,chirality)을 **한 번** 만들었다. 해당 지문을 모델 특징과2053개 bulk Tanimoto 계산에 함께 사용하고, 처음447개 최대값과 전체2053개 최대값을 한 결과에서 계산했다. 주 처리+예외 보완의 후보 Morgan 생성 횟수는 정확히 **{audit['candidate_Morgan_calls']:,}회**다. 독립 정확도 확인용20개 재계산은 검증이며 운영 생성 횟수에 포함하지 않는다.

5만 개씩 공유 메모리에 이진 지문(uint8, 약97.7MiB)과 물성(float32, 약3.1MiB)만 올렸다. GPU 추론은 내부4096개씩 수행했다. 처리 후 특징은 누적 저장하지 않고 다음 배치에 재사용했다. CPU workers12, GPU는 RTX4060이다. 전체 관측 프로세스 트리 RSS 최대값은 **{audit['peak_process_tree_RSS_bytes']/2**30:.2f} GiB**, CUDA 할당 최대값은 **{audit['peak_cuda_allocated_bytes']/2**20:.1f} MiB**다(RSS 합에는 공유 메모리 중복 계상이 포함될 수 있음).

첫50,000개는 **{benchmark['wall_seconds']:.2f}초**, 전체 예상은 **{benchmark['estimated_total_seconds']/60:.1f}분**이라고 알린 뒤 나머지를 실행했다. 첫 배치를 재사용했다. {audit['batches']}개 배치 처리 시간 합계는 **{audit['sum_processing_batch_seconds']/60:.1f}분**이며, 준비·사용자 안내·사후 검증/그림 시간은 별도다.

기본 중성화에서 원자가 오류가 난 **{repair['repaired_rows']}개**는 삭제하지 않고, FragmentParent의 원래 전하를 유지해 점수를 계산했다. 최종 status는 `ok_charge_preserved`로 구분하며 원래 오류는 `repair_audit.json`과 원본 배치에 보존했다. 이 예외적 무기/이온성 구조에 대한 모델 적용성은 낮을 수 있다. 최종 단일 Parquet에는 보완한 점수가 반영돼 있다.

## 점수 기준 검토

{chr(10).join(thresholdlines)}

이 수치는 전체 분포에 대한 기술 통계다. 임계값을 자동 확정하거나 해당 점수를 실제 활성 확률로 해석하지 않았다. 학습의 무작위 ChEMBL 분자는 비활성으로 가정했을 뿐이며 TAK-279를 놓쳤던 검증 한계도 여전히 적용된다. 모델 검증과 출처는 상위 `README.md`를 참조한다.

그림 설명: 전체 Ro5 통과2,501,912개에서 혼합/WT 분류 점수의 분포(상단, 빈도 로그축), 두 최대 Tanimoto 분포(좌하단), 낮은 점수 영역을 보기 위한 log10(score) 분포(우하단)다. 원시 점수는 보정된 활성 확률이 아니다. 우하단에서1e-12 미만 값만 표시 목적상1e-12에 놓았다.

## 이어서 실행 / 재현

프로젝트 루트에서:

```powershell
python experiment/activity_model/screen_ro5_parquet.py
python experiment/activity_model/repair_ro5_exceptions.py
python experiment/activity_model/summarize_ro5_screen.py
```

첫 명령은 완료된 배치를 건너뛰며, 입력·모델·참조·처리 코드 해시가 달라지면 혼합을 막는다. 첫 벤치마크만 실행하려면 `--max-batches 1`을 붙인다. 점수 분포만 다시 만들려면 마지막 명령을 실행한다. 최종 Parquet은 `pandas.read_parquet` 또는 PyArrow로 읽을 수 있으며, 부분 분석 시 필요한 컬럼만 읽는 것을 권장한다.
'''
    (OUT/'README.md').write_text(readme,encoding='utf-8')
    parent_readme=OUT.parent/'README.md'
    note=f'''<!-- full-ro5-summary -->
2026-11-30 추가 완료: Ro5 통과 **{total:,}개 전체**의 혼합/WT 분류 점수와 447개·2053개 참조 최대 Tanimoto를 계산했다. 점수 누락은 0개다. [전체 Parquet](full_ro5_screen/ro5_activity_scores.parquet), [분포 그림](full_ro5_screen/score_distributions.png), [실행·검증 기록](full_ro5_screen/README.md)을 참조한다. 이전 ‘전체 미실행’ 설명은 이 추가 실행 이전 상태다.
<!-- /full-ro5-summary -->'''
    old=parent_readme.read_text(encoding='utf-8')
    if '<!-- full-ro5-summary -->' in old:
        old=re.sub(r'<!-- full-ro5-summary -->.*?<!-- /full-ro5-summary -->',lambda match:note,old,flags=re.S)
    else:
        first,rest=old.split('\n',1);old=first+'\n\n'+note+'\n'+rest
    parent_readme.write_text(old,encoding='utf-8')
    metric_path=OUT.parent/'metrics.json'
    metrics=json.loads(metric_path.read_text(encoding='utf-8'))
    metrics['full_Ro5_screening']=dict(rows=total,missing_scores=0,main_reference_n=447,combined_reference_n=2053,
        parquet='full_ro5_screen/ro5_activity_scores.parquet',completion_audit='full_ro5_screen/completion_audit.json',
        histogram='full_ro5_screen/score_distributions.png',distribution_summary='full_ro5_screen/distribution_summary.json',
        interpretation='Population score distribution, not an additional activity-validation dataset')
    atomic_json(metric_path,metrics)
    print('FULLY_VERIFIED',total,'rows','errors',0,'MiB',round(final.stat().st_size/2**20,1),flush=True)
    print('THRESHOLDS',json.dumps(selected),flush=True)

if __name__=='__main__':main()
