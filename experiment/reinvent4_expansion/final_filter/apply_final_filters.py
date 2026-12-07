"""Same frozen final gates for all946 generated CNN-qualified molecules.

No refitting, threshold calibration, docking, or candidate confirmation.
"""
from pathlib import Path
import datetime,hashlib,html,json
import numpy as np,pandas as pd
from build_funnel import append_final_filters

B=Path(__file__).resolve().parent
EXP=B.parents[1]
ROOT=EXP.parent
MAJOR=['hERG','DILI','AMES','ClinTox','Caco2_Wang','HIA_Hou','Bioavailability_Ma','SR-ATAD5']


def sha(path):
    with Path(path).open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()


def save(frame,name):
    frame.to_csv(B/(name+'.csv'),index=False,encoding='utf-8-sig')
    frame.to_parquet(B/(name+'.parquet'),index=False,compression='zstd')


def write(name,data):
    (B/name).write_text(json.dumps(data,indent=2,ensure_ascii=False,allow_nan=False),encoding='utf-8')


def md(frame):
    def cell(x):
        if pd.isna(x):return '—'
        return str(x).replace('|','\\|').replace('\n',' ')
    return '\n'.join(['| '+' | '.join(map(cell,frame.columns))+' |','| '+' | '.join(['---']*len(frame.columns))+' |']+
                     ['| '+' | '.join(map(cell,r))+' |' for r in frame.itertuples(index=False,name=None)])


def compact_funnel(frame):
    result=frame[['stage','n','excluded_since_parent','scaffold_n','threshold','basis_and_limit']].copy()
    result.columns=['단계','분자 수','추가 제외','골격 수','임계값·규칙','근거·한계']
    for col in ['분자 수','추가 제외','골격 수']:
        result[col]=result[col].map(lambda x:'—' if pd.isna(x) else f'{int(x):,}')
    return result


def main():
    inputs=[B/'chemistry_946.parquet',B/'admet/admet_predictions_946.parquet',B/'admet/audit.json',
        B/'pre_final_funnel.parquet',EXP/'final_selection/selection_policy.json',
        EXP/'admet_ai_full/filter_policy.json',EXP/'final_selection/final_funnel.csv',
        EXP/'final_selection/final_candidates_5.parquet',B.parent/'analysis/generated_vs_own_parent.parquet']
    sources={str(p.relative_to(ROOT)).replace('\\','/'):sha(p) for p in inputs}
    chemistry=pd.read_parquet(inputs[0]);admet=pd.read_parquet(inputs[1])
    assert len(chemistry)==len(admet)==946 and chemistry.generated_id.is_unique and admet.generated_id.is_unique
    aligned=admet.set_index('generated_id').loc[chemistry.generated_id]
    assert aligned.smiles.tolist()==chemistry.smiles.tolist()
    rows=chemistry.merge(admet.drop(columns=['smiles']),on='generated_id',validate='one_to_one')
    original=json.loads(inputs[4].read_text(encoding='utf-8'));policy=json.loads(inputs[5].read_text(encoding='utf-8'))
    normal=next(x for x in policy['strictness_levels'] if x['name']=='normal')
    upper=normal['adverse_percentile_upper_bound'];eps=original['ADMET_boundary_floating_point_tolerance']
    cutoff=original['solubility_logS_threshold'];assert len(policy['selected_endpoints'])==30 and policy['reference_rows']==2579
    assert cutoff==-5.4070321554440035 and upper==98.25513765025204 and eps==1e-10
    endpoint_rows=[];bad={g:[] for g in rows.generated_id};unknown={g:[] for g in rows.generated_id}
    directions=[];adverse=[]
    for endpoint in policy['selected_endpoints']:
        ep=endpoint['endpoint'];direction=endpoint['preferred_direction'];high=direction=='높음 선호'
        assert direction in ['높음 선호','낮음 선호']
        pct=rows[ep+'_drugbank_approved_percentile'].to_numpy(float)
        transformed=100-pct if high else pct
        ok=np.isfinite(pct)&(transformed<=upper+eps)
        adverse.append(transformed)
        directions.append(dict(endpoint=ep,preferred_direction=direction,operator='>=' if high else '<=',
                               percentile_boundary=100-upper if high else upper,reference_n=2579,
                               level='normal',source_url=endpoint['source_url']))
        for idx,gid in enumerate(rows.generated_id):
            endpoint_rows.append(dict(generated_id=gid,endpoint=ep,raw_prediction=rows.iloc[idx][ep],
                percentile=pct[idx],preferred_direction=direction,operator='>=' if high else '<=',
                boundary=100-upper if high else upper,adverse_percentile=transformed[idx],passed=bool(ok[idx])))
            if not np.isfinite(pct[idx]):unknown[gid].append(ep)
            elif not ok[idx]:bad[gid].append(ep)
    adverse=np.asarray(adverse)
    rows['ADMET_worst_adverse_percentile']=np.max(adverse,axis=0)
    rows['ADMET_unknown']=~np.isfinite(adverse).all(axis=0) | rows.admet_status.ne('ok')
    rows['pass_ADMET_normal']=~rows.ADMET_unknown & (rows.ADMET_worst_adverse_percentile<=upper+eps)
    rows['ADMET_failed_endpoints']=[json.dumps(bad[g]) for g in rows.generated_id]
    rows['ADMET_unknown_endpoints']=[json.dumps(unknown[g]) for g in rows.generated_id]
    rows['pass_solubility_P25']=rows.professor_pred_logS_recomputed>=cutoff
    rows['pass_LE_ge_0p30']=rows.ligand_efficiency_docking>=.30
    rows['passes_final_criteria']=rows.pass_solubility_P25 & rows.pass_ADMET_normal & rows.pass_PAINS & rows.pass_LE_ge_0p30
    rows['final_selection_confirmed']=False
    rows['selection_status']='same_final_criteria_pass_for_review; generated_candidates_not_confirmed'
    rows['solubility_threshold_logS']=cutoff;rows['ADMET_level']='normal';rows['DrugBank_reference_n']=2579
    failed_criteria=[]
    for r in rows.itertuples():
        failed_criteria.append(json.dumps([n for n,col in [('solubility_P25','pass_solubility_P25'),('ADMET_normal','pass_ADMET_normal'),('PAINS','pass_PAINS'),('LE_ge_0p30','pass_LE_ge_0p30')] if not getattr(r,col)]))
    rows['failed_final_criteria']=failed_criteria
    save(rows,'decisions_946')
    endpoint_df=pd.DataFrame(endpoint_rows);save(endpoint_df,'ADMET_endpoint_decisions_946x30')
    save(pd.DataFrame(directions),'ADMET_normal_boundaries_30')
    passed=rows[rows.passes_final_criteria].sort_values(['affinity','generated_id']).copy().reset_index(drop=True)
    passed.insert(0,'display_rank_by_affinity',np.arange(1,len(passed)+1))
    save(passed,'passed_candidates')
    reportcols=['display_rank_by_affinity','generated_id','affinity','CNNscore','CNNaffinity','ligand_efficiency_docking',
        'parent_candidate_labels','parent_chembl_ids','max_tanimoto_jh2_447','professor_pred_logS_recomputed',
        'professor_approved_2579_percentile']+[ep+'_drugbank_approved_percentile' for ep in MAJOR]+[
        'jh2_mixed_classifier_score','sa_score','smiles','bm_scaffold_recomputed','final_selection_confirmed']
    save(passed[reportcols],'passed_candidates_report')
    save(rows[~rows.passes_final_criteria],'excluded_candidates_with_reasons')
    specs=[
        dict(stage_id='solubility_P25',stage='용해도 P25',mask='pass_solubility_P25',threshold=f'교수님 예측 logS ≥ {cutoff}',
             basis_and_limit='기존 저장 모델·승인 참조2579개 P25 고정; 참조1935개(75.03%) 유지; 표시값 −5.407032와 통과 집합 동일',evidence_type='기존 동일 모델 참조 보정'),
        dict(stage_id='ADMET_normal',stage='ADMET 보통',mask='pass_ADMET_normal',threshold=f'30항목 모두: 낮음 선호 ≤{upper}, 높음 선호 ≥{100-upper}',
             basis_and_limit='기존 승인 참조2579개 중1940개(75.22%) 공동 유지 경계; 맥락 의존 항목 제외; 새 보정 없음',evidence_type='기존 승인 참조 공동 보정'),
        dict(stage_id='PAINS_final',stage='PAINS 제외 재확인',mask='pass_PAINS',threshold='RDKit PAINS A+B+C480패턴 매칭0',
             basis_and_limit='생성 후 필터와 같은 카탈로그 재검사; 앞 단계 통과 집합이므로 추가 제외0이어도 정상',evidence_type='기존 구조 경고 필터'),
        dict(stage_id='LE_final',stage='동일 최종 기준 통과',mask='pass_LE_ge_0p30',threshold='−선정 affinity / 중원자 수 ≥0.30',
             basis_and_limit='사용자가 채택한 기존 도킹LE 기준; 실측 열역학·효능 기준 아님; 후보 확정 아님',evidence_type='기존 사용자 채택 LE 기준')]
    pre=pd.read_parquet(inputs[3]);funnel=append_final_filters(pre,rows,specs,project=ROOT)
    assert set(funnel.attrs['final_pass_generated_ids'])==set(passed.generated_id)
    save(funnel,'expansion_funnel');last=funnel.tail(4)
    stages=last[['stage_id','stage','n','excluded_since_parent','scaffold_n']].copy()
    stages['input_n']=stages.n+stages.excluded_since_parent
    save(stages,'sequential_final_filters')
    stage_text=compact_funnel(funnel)
    (B/'expansion_funnel.md').write_text('# 확장 트랙 깔때기\n\n'+md(stage_text)+'\n\n골격은 원자·결합 유형을 유지한 Bemis–Murcko이며 종류 계산에서 입체·동위원소를 제거한다. 빈 골격은 별도 범주다. 이번 집합에는 비고리 분자가 없다. 원래 트랙과 같은10개 열을 보존하고 골격 열을 추가했다.\n',encoding='utf-8')
    old_funnel=pd.read_csv(inputs[6]);old_funnel['track']='original';funnel_out=funnel.copy();funnel_out['track']='expansion'
    save(pd.concat([old_funnel,funnel_out],ignore_index=True),'both_tracks_long_format')
    old5=pd.read_parquet(inputs[7]);parents=pd.read_parquet(inputs[8])
    own_improved=parents[parents.better_all_three & parents.generated_id.isin(passed.generated_id)]
    save(own_improved,'passed_own_parent_three_metric_improvements')
    best_original=dict(affinity=float(old5.affinity.min()),CNNaffinity=float(old5.CNNaffinity.max()),LE=float(old5.ligand_efficiency_docking.max()))
    improvement=dict(beats_best_original_affinity_n=int((passed.affinity<best_original['affinity']).sum()),
        beats_best_original_CNNaffinity_n=int((passed.CNNaffinity>best_original['CNNaffinity']).sum()),
        beats_best_original_LE_n=int((passed.ligand_efficiency_docking>best_original['LE']).sum()),
        beats_own_parent_all_three_n=int(own_improved.generated_id.nunique()))
    audit=dict(complete=True,created_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),input_n=946,
        original_5_unchanged=True,final_selection_confirmed=False,model_retrained=False,reference_recalibrated=False,
        passed_n=len(passed),passed_scaffold_n=int(passed.bm_scaffold_recomputed.nunique()),
        sequential_counts=[dict(stage=r.stage,input_n=int(r.input_n),newly_excluded_n=int(r.excluded_since_parent),remaining_n=int(r.n),scaffold_n=int(r.scaffold_n)) for r in stages.itertuples()],
        independent_counts=dict(solubility=int(rows.pass_solubility_P25.sum()),ADMET_normal=int(rows.pass_ADMET_normal.sum()),PAINS=int(rows.pass_PAINS.sum()),LE=int(rows.pass_LE_ge_0p30.sum())),
        ADMET_unknown_n=int(rows.ADMET_unknown.sum()),same_thresholds=True,
        logS_cutoff=cutoff,ADMET_reference_n=2579,ADMET_max_adverse_percentile=upper,
        ADMET_boundary_epsilon=eps,LE_min=.30,PAINS_catalog_n=480,similarity_reference_n=447,
        all_passed_chembl37_novel=bool(passed.chembl37_novel_structure.all()),
        input_equals_pass_plus_excluded=bool(len(passed)+int((~rows.passes_final_criteria).sum())==946),
        best_original_values=best_original,after_final_filter_improvements=improvement,
        source_hashes=sources,source_hashes_unchanged=all(sha(ROOT/k)==v for k,v in sources.items()))
    write('filter_audit.json',audit)
    finalpolicy=dict(original_policy_source='experiment/final_selection/selection_policy.json',original_policy_sha256=sha(inputs[4]),
        logS_cutoff_full_precision=cutoff,user_display_cutoff=-5.407032,ADMET_level='normal',ADMET_reference_n=2579,
        ADMET_normal_upper_adverse_percentile=upper,ADMET_n_endpoints=30,ADMET_boundary_epsilon=eps,
        PAINS_pattern_catalog='RDKit PAINS A+B+C480',LE_min=.30,final_selection_confirmed=False,
        presentation_order='affinity ascending after fixed CNNscore>=.80 pose selection; no new rank cutoff',
        maximum_Tanimoto='447 frozen JH2 actives; Morgan r2/2048/includeChirality=True; not only the five parents')
    write('applied_policy.json',finalpolicy)
    display=passed[['generated_id','parent_candidate_labels','affinity','CNNscore','CNNaffinity','ligand_efficiency_docking','max_tanimoto_jh2_447','professor_pred_logS_recomputed']].copy()
    display.columns=['ID','출발 구조','affinity','CNNscore','CNNaffinity','LE','최대 Tanimoto(447)','교수님 logS']
    display['출발 구조']=display['출발 구조'].map(lambda s:', '.join(json.loads(s)))
    for col in display.columns[2:]:display[col]=display[col].map(lambda x:f'{x:.4f}')
    adisplay=passed[['generated_id']+[e+'_drugbank_approved_percentile' for e in MAJOR]].copy()
    adisplay.columns=['ID','hERG ↓','DILI ↓','AMES ↓','ClinTox ↓','Caco-2 ↑','HIA ↑','경구 생체이용률 ↑','SR-ATAD5 ↓']
    for col in adisplay.columns[1:]:adisplay[col]=adisplay[col].map(lambda x:f'{x:.2f}')
    full_display=display.merge(adisplay,on='ID',validate='one_to_one')
    full_display.to_csv(B/'passed_candidates_display.csv',index=False,encoding='utf-8-sig')
    # Entire passing set shown, without another implicit top-N filter.
    css='body{font:15px system-ui,sans-serif;margin:24px;color:#20252b}h1{font-size:24px}table{border-collapse:collapse;font-size:12px}th,td{border:1px solid #ccd4da;padding:6px;white-space:nowrap}th{background:#edf3f7;position:sticky;top:0}tr:nth-child(even){background:#f7f9fb}.scroll{overflow:auto;max-height:80vh}.tracks{display:grid;grid-template-columns:1fr 1fr;gap:24px}.tracks th,.tracks td{white-space:normal;min-width:65px}input{padding:8px;width:420px}@media(max-width:1000px){.tracks{grid-template-columns:1fr}}'
    candidates_html='<!doctype html><html lang="ko"><meta charset="utf-8"><title>확장 트랙 동일 기준 통과 목록</title><style>'+css+'</style><body>'
    candidates_html+=f'<h1>동일 최종 기준 통과 {len(passed):,}개 / 골격 {audit["passed_scaffold_n"]:,}종</h1><p>후보 확정 아님. 전체 통과 목록을 affinity 오름차순으로 표시했습니다. 최대 Tanimoto는 JH2활성447개 기준입니다.</p><p>백분위 ↓낮음 선호, ↑높음 선호. 승인 참조2579개. 표시 반올림 이전 값으로 판정했습니다.</p><p><a href="passed_candidates_report.csv">전체 정밀 값CSV</a> · <a href="README.md">보고서</a> · <a href="tracks_side_by_side.html">두 트랙 깔때기</a></p><label>표 검색 <input id="search" type="search" placeholder="ID 또는 출발 구조"></label><p id="visible"></p><div class="scroll">'
    candidates_html+=full_display.to_html(index=False,escape=True,table_id='candidates')+'</div>'
    candidates_html+='''<script>const rows=Array.from(document.querySelectorAll('#candidates tbody tr'));const input=document.getElementById('search');function filter(){const q=input.value.toLowerCase();let n=0;rows.forEach(r=>{const show=r.textContent.toLowerCase().includes(q);r.hidden=!show;if(show)n++;});document.getElementById('visible').textContent='표시 '+n+' / 전체 '+rows.length+'개';}input.addEventListener('input',filter);filter();</script></body></html>'''
    (B/'passed_candidates.html').write_text(candidates_html,encoding='utf-8')
    old_display=old_funnel[['stage','n','count_unit','threshold','basis_and_limit']].copy()
    old_display.columns=['단계','개수','집계 단위','규칙','근거·한계']
    side='<!doctype html><html lang="ko"><meta charset="utf-8"><title>기존·확장 트랙 깔때기</title><style>'+css+'</style><body><h1>기존·확장 트랙 깔때기</h1><p>두 열은 별도 흐름입니다. 같은 행 위치가 동일한 선별 단계라는 뜻은 아닙니다. 기존 트랙의 ID/구조 집계 단위를 보존했습니다. 기존 전수 단계의 미계산 골격 수는 추정해서 채우지 않았습니다.</p><div class="tracks"><section><h2>기존 ChEMBL 트랙</h2>'+old_display.to_html(index=False,escape=True)+'</section><section><h2>REINVENT 확장 트랙</h2>'+stage_text.to_html(index=False,escape=True)+'</section></div></body></html>'
    (B/'tracks_side_by_side.html').write_text(side,encoding='utf-8')
    section=stages[['stage','input_n','excluded_since_parent','n','scaffold_n']].copy()
    section.columns=['기준','입력','추가 제외','남은 분자','남은 골격']
    report=f'''# 생성 구조에 기존 최종 기준 적용

**946개에 동일 기준을 적용한 결과 {len(passed):,}개, Bemis–Murcko 골격 {audit['passed_scaffold_n']:,}종이 통과했다.** 이는 기준 통과 목록이며 새 최종 후보 확정은 아니다. 기존 최종5개와 원래 모델은 그대로다.

## 단계별 결과

{md(section)}

용해도·ADMET·PAINS·LE 순서의 누적 탈락 수다. 기준 하나씩만 적용하면 용해도{audit['independent_counts']['solubility']}개, ADMET{audit['independent_counts']['ADMET_normal']}개, PAINS{audit['independent_counts']['PAINS']}개, LE{audit['independent_counts']['LE']}개가 통과하므로 독립 개수를 합쳐 누적 탈락 수로 해석하면 안 된다. PAINS는 생성 직후 이미 제외한 집합을 재검사해 추가 탈락이 없다. ADMET 실패·미확인 {audit['ADMET_unknown_n']}개.

## 동일 기준의 범위

- 용해도는 저장된 교수님 모델과 원본6물성 함수만 사용했다. 재학습 없음. 전체정밀도 경계 `logS ≥ {cutoff}`를 유지했으며 사용자 표시값 −5.407032로 판정해도 이번946개 통과 여부는 같다. 기존5개 logS 재현 오차0.
- ADMET-AI2.0.1·기존10개 가중치·동결 승인참조2579개를 유지했다. 패키지 기본2845개 참조로 바꾸지 않았다. 모든946개 GPU추론 성공. 기존5개의150개 비교백분위가 정확히 일치했다.
- ADMET 보통은 방향이 정해진30항목을 모두 통과: 낮음 선호 ≤{upper}, 높음 선호 ≥{100-upper}. 기존수치허용오차1e-10 유지. 승인참조1940/2579=75.22%를 유지하도록 이미 보정한 경계다. 새 후보에 맞춰 경계를 조정하지 않았다. [항목별 경계](ADMET_normal_boundaries_30.csv).
- BBB·혈장단백결합·분포용적·반감기 등 맥락의존 항목은 값만 보존한다. PAINS A+B+C480패턴0개, LE=−선정affinity/중원자수≥0.30.
- 최대 Tanimoto는 기존 JH2활성447개 기준이다. Morgan반지름2·2048bits·chirality 포함, 기존참조를 그대로 사용했다. 신규성 필터를 추가로 바꾸지 않았다.
- 75%는 각 참조 정책의 유지율이지 생성 후보의75% 유지 약속이 아니다. 최종조합은 안전성 인증이 아니다.

## 통과 목록

[전체{len(passed)}개 표](passed_candidates.html) · [요청된 핵심 값CSV](passed_candidates_report.csv) · [모든 점수·endpoint·구조CSV](passed_candidates.csv) · [parquet](passed_candidates.parquet)

아래는 affinity순 처음10개 미리보기이며 추가선별·확정이 아니다. 세 점수는 동일한 선정 포즈의 값이다.

{md(display.head(10))}

같은10개의 주요ADMET백분위:

{md(adisplay.head(10))}

↑높음 선호, ↓낮음 선호. 모든 통과 분자의30개 필터 항목과 나머지 저장 항목은 전체표·CSV에 있다. [946개 판정행렬](decisions_946.parquet), [탈락사유](excluded_candidates_with_reasons.csv), [946×30 항목별 판정](ADMET_endpoint_decisions_946x30.parquet).

## 확장 트랙 전체 깔때기

{md(stage_text)}

[기존 트랙과 나란히 보기](tracks_side_by_side.html) · [확장 깔때기CSV](expansion_funnel.csv) · [두 트랙 long-format CSV](both_tracks_long_format.csv)

원래 트랙 깔때기와 같은10개 기본열을 유지하고 골격열을 추가했다. 원래 트랙에는 A/B 상위20개 검토 규모가 있고 확장 트랙에는 보상 상위1000개 도킹 규모가 있으므로, 두 최종개수만으로 선별 성능을 비교하지 않는다. 기존 트랙의 미계산 골격 수는 새 값으로 추정하지 않았다. 골격 수는 입체·동위원소를 제거한 Bemis–Murcko이며 기존5개 대비 새로운 골격과 ChEMBL 전체 대비 새로운 골격을 혼동하지 않는다.

## 동일 기준 적용 후 비교

기존5개의 최고값을 넘은 통과 분자는 affinity {improvement['beats_best_original_affinity_n']}개, CNNaffinity {improvement['beats_best_original_CNNaffinity_n']}개, LE {improvement['beats_best_original_LE_n']}개다. 자신의 출발 구조보다 세 지표 모두 좋은 분자는 {improvement['beats_own_parent_all_three_n']}개가 남았다. [해당 쌍 비교](passed_own_parent_three_metric_improvements.csv). 도킹 점수의 숫자상 개선이며 실험적 약효·선택성 개선은 아니다.

## 재현과 감사

```powershell
C:/Python314/python.exe experiment/reinvent4_expansion/final_filter/annotate_chemistry.py
./experiment/admet_ai/.venv/Scripts/python.exe experiment/reinvent4_expansion/final_filter/run_admet_946.py
C:/Python314/python.exe experiment/reinvent4_expansion/final_filter/build_funnel.py
C:/Python314/python.exe experiment/reinvent4_expansion/final_filter/apply_final_filters.py
```

[화학·용해도 감사](chemistry_audit.json) · [GPU추론 감사](admet/audit.json) · [백분위 독립검증](admet/verification.json) · [최종필터 감사](filter_audit.json) · [동일정책 사본](applied_policy.json)

도킹 원래9000포즈는 [압축SDF](../docking/all_poses.sdf.gz)에 보존했다. 이번 단계에서 도킹은 다시 실행하지 않았다.
'''
    (B/'README.md').write_text(report,encoding='utf-8')
    print(json.dumps(audit,ensure_ascii=True),flush=True)


if __name__=='__main__':main()
