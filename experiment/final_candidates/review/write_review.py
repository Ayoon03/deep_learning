"""Read-only proposal report, interactive fixed-policy comparison, and validation."""
from analyze_review import *
import itertools,html

def table(frame,decimals=4):
    out=['| '+' | '.join(frame.columns)+' |','|'+'|'.join(['---']*len(frame.columns))+'|']
    for row in frame.itertuples(index=False,name=None):
        out.append('| '+' | '.join(f'{x:.{decimals}f}' if isinstance(x,(float,np.floating)) else str(x).replace('|',' / ') for x in row)+' |')
    return '\n'.join(out)

def main():
    d=pd.read_parquet(BASE/'reviewed_20_candidates.parquet')
    ranked=d.sort_values('LE_rank_20')
    summary=json.loads((BASE/'analysis_summary.json').read_text(encoding='utf-8'))
    statsdf=pd.read_parquet(BASE/'size_bias_statistics.parquet')
    same=pd.read_parquet(BASE/'candidate_same_size_comparison.parquet')
    levels=pd.read_parquet(BASE/'ADMET_level_summary.parquet')
    independent=pd.read_parquet(BASE/'independent_filter_counts.parquet')
    funnel=pd.read_parquet(BASE/'sequential_filter_counts.parquet')
    pains=pd.read_parquet(BASE/'pains_matches.parquet')
    labels={'LE_rank_20':'LE 순위','candidate_label':'후보','chembl_id':'ChEMBL ID','heavy_atoms':'중원자 수',
        'affinity':'affinity','ligand_efficiency_docking':'LE','affinity_rank_20':'affinity 순위','PAINS_patterns':'PAINS 패턴'}
    le_table=ranked[list(labels)].rename(columns=labels)
    modelstats=statsdf[statsdf.group=='all'][['pose_selection','n','spearman_affinity_HAC','pearson_affinity_HAC','OLS_slope_kcal_mol_per_heavy_atom','OLS_R_squared']].copy()
    modelstats.columns=['포즈 기준','분자 수','Spearman ρ','Pearson r','OLS 기울기','OLS R²']
    groupstats=statsdf[(statsdf.pose_selection=='best_affinity_all_9')&(statsdf.group.isin(['activity_only','both','similarity_only']))][['group','n','spearman_affinity_HAC']].copy()
    groupstats.columns=['집단','분자 수','Spearman ρ']
    counts=independent[['criterion','retained_n','excluded_n','retained_A','retained_B']].copy()
    counts.columns=['단독 적용 기준','통과','탈락','통과 A','통과 B']
    names={'loose':'느슨','normal':'보통','strict':'엄격'}
    threshold=levels[['level','reference_retained','reference_total','low_preferred_max_percentile','high_preferred_min_percentile']].copy()
    threshold['level']=threshold.level.map(names)
    threshold.columns=['단계','승인 약물 실제 통과','참조 수','낮음 선호 ≤','높음 선호 ≥']
    paths=[]
    for level in LEVELS:
        ff=funnel[funnel.level==level]
        paths.append({'단계':names[level],'시작':20,'logS 후':int(ff.iloc[0].remaining_n),'ADMET 후':int(ff.iloc[1].remaining_n),
            'PAINS 후':int(ff.iloc[2].remaining_n),'LE 후':int(ff.iloc[3].remaining_n),'남는 후보':ff.iloc[-1].remaining_labels})
    proposal=d[d.candidate_label.isin(['A09','B10','B08'])].copy()
    proposal['제안 구분']=proposal.candidate_label.map({'A09':'주 제안 A','B10':'주 제안 B','B08':'느슨 단계 예비'})
    proposal_cols=['제안 구분','candidate_label','chembl_id','affinity','CNNscore','CNNaffinity','heavy_atoms','ligand_efficiency_docking','max_tanimoto_jh2_447','pred_logS_professor_log10_mol_L']
    proposal_table=proposal[proposal_cols].rename(columns={'candidate_label':'후보','chembl_id':'ID','heavy_atoms':'중원자 수',
        'ligand_efficiency_docking':'LE','max_tanimoto_jh2_447':'최대 Tanimoto','pred_logS_professor_log10_mol_L':'logS'})
    save(proposal,'proposal_primary_and_reserve')
    parts=['# 후보 20개 검토: 크기 편향·ligand efficiency·PAINS·고정 기준 좁히기',
        '**주 제안은 A09(CHEMBL6037818)와 B10(CHEMBL4991561), 느슨 단계 예비는 B08(CHEMBL5639330)이다. 사용자 확인 전이며 최종 확정하지 않았다. 원래 20개 목록·포즈·그림은 수정하지 않았다.**',
        '[표와 기준 조합을 비교하는 HTML](index.html) · [20개 전체 검토 CSV](reviewed_20_candidates.csv) · [LE 순위 CSV](LE_ranked_20.csv)',
        '## 1. 전체 16,276개 크기–점수 관계',
        '전체 도킹 성공 고유 구조 16,276개를 모두 포함했다. 주 산점도는 분자별 저장된 9개 포즈 중 affinity 최저값을 사용하며 CNNscore로 제외하지 않았다. 별도로 기존 CNNscore 최상위 포즈 기준 16,276개와, 현재 후보 선별 규칙인 CNNscore ≥ 0.80 통과 포즈 중 최저 affinity 기준 7,932개를 비교했다. 모든 산점도 점은 각 패널과 동일한 포즈 규칙을 따른다. 특히 전체 패널의 A/B 점은 원래 20개 선정 포즈와 다를 수 있다.',
        table(modelstats),
        '**이 자료에서 크기와 유리한 affinity 사이의 연관은 분명하다.** 전체 자료의 Spearman ρ는 −0.5497, Pearson r은 −0.5260이다. OLS의 −0.0959 kcal/mol/원자는 자료에서 관측한 선형 기울기이며, 원자 하나를 실제로 더하면 그만큼 결합력이 좋아진다는 인과 효과가 아니다. 중원자 수 단독 선형식의 R²는 0.2767이다. 큰 분자 구간까지 단조롭게 좋아지는 것은 아니며 선형식만으로 모든 구조를 설명할 수 없다.',
        '그룹별로도 같은 방향의 상관이 나타났다.',table(groupstats),
        '주 산점도에는 중원자 수 1~86의 전체 범위를 그대로 포함했다. 극단 크기를 임의로 지우거나 도킹 모집단을 바꾸지 않았다. CNNscore ≥ 0.80 비교에서도 범위 8~47, ρ=−0.5569로 경향이 유지된다. 이 결과는 이미 활성/유사도로 선별된 라이브러리 내의 연관이며 실제 결합 에너지와 점수 함수의 크기 편향을 인과적으로 분리한 검증은 아니다.',
        '[전체 16,276개 affinity–중원자 수 산점도](figures/affinity_vs_heavy_atoms_best_affinity_all_9.png) · [PDF](figures/affinity_vs_heavy_atoms_best_affinity_all_9.pdf) · [현재 CNNscore ≥ 0.80 조건의 산점도](figures/affinity_vs_heavy_atoms_CNNscore_ge_0p80_best_affinity.png) · [기존 CNNscore 최상위 포즈 비교](figures/affinity_vs_heavy_atoms_CNNscore_best_pose.png)',
        '### B01의 −13.965는 크기 때문인가?',
        'B01(CHEMBL137369)은 **중원자 32개**, 20개 후보의 중앙값은 34개다. 원래 선정 포즈 affinity −13.96476을 나눈 **LE는 0.4364, 20개 중 3위**다. 전체 자료에서 중원자가 정확히 32개인 **1,212개 중 affinity 1위**이며, 그 집단 중앙값 −9.5076보다 4.4572 kcal/mol 더 낮다. 같은 원자 수를 가진 구조와 비교해도 점수가 높으므로 크기만으로 설명하기 어렵다. 이것은 계산 점수의 비교이지 실제 결합력이 검증됐다는 뜻은 아니다.',
        '현재 CNNscore ≥ 0.80 포즈 규칙으로도 같은 크기 577개 중 1위다. 다만 B01은 logS −6.2749로 용해도 기준에 미달하고, ADMET 느슨 단계에서 DILI·NR-AhR·SR-ARE·SR-MMP가 경계를 넘으므로 아래 주 제안에서는 제외된다. [동일 중원자 수 비교 원자료](candidate_same_size_comparison.csv)',
        '## 2. 20개 ligand efficiency 및 재순위',
        '**LE = −선정 포즈 affinity / 중원자 수**, 단위 kcal/mol/중원자. 수소는 분모에서 제외했다. 20개 LE는 원래 CNNscore ≥ 0.80 조건에서 선택했던 바로 그 포즈로 계산했다. 중원자 수는 전체 16,276개의 model_smiles에서 RDKit으로 다시 계산해 저장값과 전부 일치함을 확인했다.',
        table(le_table),
        '20개 LE의 최소/25%/중앙값/75%/최대는 **0.2557 / 0.3122 / 0.3321 / 0.3759 / 0.4859**다. 중원자 수는 24~43개이다. [LE 순위 그림](figures/ligand_efficiency_20.png)',
        '**LE ≥ 0.30을 검토 기준으로 제안한다.** 사용자가 제시한 관례적 참조값을 유지하면 17개 통과, A03·A04·A08의 3개 탈락이다. 이들은 각각 중원자 40·42·43개이며 LE 0.2824·0.2668·0.2557이다. 관측 순위에 맞춰 0.33이나 다른 새로운 경계를 만들지 않았다. 이 3개는 모두 기존 용해도 기준에도 미달해 최종 교집합 수를 추가로 줄이지는 않는다.',
        '고전적인 LE는 결합 자유에너지를 중원자 수로 정규화한 값이다. 여기서는 도킹 예측값으로 대체했으므로 **도킹 기반 대리지표**로 해석해야 한다. 0.30을 이 타겟에서 검증된 실험 임계값으로 부르지 않는다. 또한 LE는 작은 분자에 유리한 성질이 있으므로 affinity·용해도·PAINS·ADMET을 함께 본다. [Hopkins et al., 원 논문](https://doi.org/10.1016/S1359-6446(04)03069-7) · [LE 지표의 한계에 대한 원저자 논의](https://pmc.ncbi.nlm.nih.gov/articles/PMC4060940/)',
        '## 3. PAINS',
        'RDKit 2026.09.2의 PAINS A+B+C 전체 **480개** 필터를 원래 model_smiles에 적용했다. 3개 분자에서 총 4개 패턴 항목이 검출됐고 기존 PAINS_alert 값과 일치한다.',
        table(pains[['candidate_label','chembl_id','pattern_name']].rename(columns={'candidate_label':'후보','chembl_id':'ID','pattern_name':'검출 패턴'})),
        'B03은 catechol_A, B06은 quinone_A, B07은 quinone_A 및 anthranil_one_A 패턴이다. 괄호의 숫자는 카탈로그 패턴명 일부이며 이 분자에서 검출된 개수가 아니다. 패턴 SMARTS·필터 출처·실제로 매칭된 원자 번호를 [pains_matches.csv](pains_matches.csv)에 보존하고, [검출 부위 그림](figures/pains_matched_patterns.png)에 강조했다.',
        '사용자 요청대로 PAINS 검출 분자는 제안 교집합에서 제외한다. 패턴 검출은 실제 실험 간섭의 확증이 아니고, 미검출도 간섭이 없다는 보증은 아니다. LE 1위 B06도 PAINS에 해당하므로 LE만으로 후보를 고르면 안 되는 사례다. [RDKit 공식 FilterCatalog](https://www.rdkit.org/docs/source/rdkit.Chem.rdfiltercatalog.html) · [원 PAINS 논문](https://doi.org/10.1021/jm901137j)',
        '## 4. 고정 기준과 단계별 탈락 수',
        '- 교수님 predict.py의 `pred_logS >= -4`를 그대로 사용했다.\n- ADMET은 승인 약물 2,579개로 이미 보정한 느슨/보통/엄격 **30항목 전체** 정책을 그대로 사용했다. 이전 20개 표에 발췌한 11항목만으로 판정하지 않았다.\n- PAINS 검출 없음 및 제안 LE ≥ 0.30을 결합했다.\n- 추가 도킹, 모델 재학습, ADMET 재추론, 새로운 백분위 경계 보정은 하지 않았다.',
        table(threshold,decimals=6),
        '30개 방향성 항목을 **모두 만족하는 승인 약물의 전체 통과율**이 약 90%·75%·50%가 되도록 보정한 경계다. 개별 endpoint에 각각 90/75/50백분위를 적용하는 방식이 아니다. 저장된 기준을 참조 약물 자료로 재현했고 20개 판정은 기존 decision_matrix와 모두 일치했다. 맥락 의존 항목은 필터에서 제외되어 있다. 기존과 같이 이 기준은 계산상 선별/깔때기 비교용이며 안전성 인증 기준이 아니다.',
        '[30개 endpoint별 기존 경계](ADMET_endpoint_thresholds.tsv) · [기존 정책 사본](ADMET_filter_policy_snapshot.json) · [20개×30항목×3단계 판정](ADMET_endpoint_decisions_30x20x3.csv) · [탈락 endpoint만 보기](ADMET_failed_endpoints.csv)',
        '### 각 기준을 20개에 단독 적용',table(counts),
        '서로 중복되는 탈락 사유가 있으므로 단독 탈락 수를 더하면 안 된다.',
        '### 순차 적용: 용해도 → ADMET → PAINS → LE',table(pd.DataFrame(paths)),
        '용해도에서 15개가 제외되고 A09·B06·B08·B09·B10의 5개가 남는다. 느슨 ADMET에서 B06·B09가 추가 제외된다. 보통/엄격 ADMET에서는 B08도 제외된다. 이 순서에서는 PAINS 양성인 B06이 ADMET에서 먼저 제외되므로 PAINS 단계 추가 탈락 수는 0이다. PAINS 기준을 사용하지 않았다는 뜻은 아니다. 기준 순서를 바꿔도 동일한 고정 기준의 최종 교집합은 같다. [단계별 신규 탈락 수](sequential_filter_counts.csv)',
        '## 5. 제안 — 사용자 확인 전',table(proposal_table),
        '**주 제안: A09(CHEMBL6037818) + B10(CHEMBL4991561).** 두 분자는 logS ≥ −4, PAINS 음성, LE ≥ 0.30뿐 아니라 ADMET 엄격 단계까지 모두 통과한다. 보통에서 엄격으로 바꿔도 이 두 분자가 유지되므로 이번 20개 내에서는 보정 단계 선택에 따른 결과 변화가 없다. 원래 두 갈래 목적을 유지해 A에서 1개, B에서 1개를 제안한다. LE로 정렬하면 B10(0.3984), A09(0.3328) 순서다.',
        '**느슨 단계 예비: B08(CHEMBL5639330).** logS −3.4342, LE 0.3626, PAINS 미검출이고 느슨 ADMET은 통과한다. 보통에서는 DILI 백분위 **98.6041 > 98.2551**, 엄격에서는 DILI와 SR-ATAD5가 경계를 넘어 통과하지 못한다. 주 제안에 포함시키려고 기존 경계를 완화하지 않았다.',
        'A01은 ADMET 엄격/PAINS/LE는 통과하지만 logS −4.0893으로 정해진 −4 경계에 미달하므로 포함하지 않았다. 경계 부근 예측의 불확실성과 별개로 이번 판정은 원래 규칙을 그대로 지켰다.',
        '[느슨 단계 3개 제안 CSV](proposed_loose.csv) · [보통 단계 2개 제안 CSV](proposed_normal.csv) · [엄격 단계 2개 제안 CSV](proposed_strict.csv) · [주 제안·예비 합본](proposal_primary_and_reserve.csv)',
        '## 파일·검증·출처',
        '모든 산점도는 PNG/PDF, 좌표 데이터는 population_*.csv/parquet로 저장했다. 원래 20개 목록은 그대로 보존하고 이번 결과는 review/ 아래에만 저장했다. 원본 해시, 계산 기준, 소프트웨어 버전은 analysis_summary.json, 재검증은 validation.json에 있다. 모든 제안 파일은 proposal_only_not_confirmed=True이며 최종 확정 상태를 바꾸지 않았다.',
        '- Hopkins, A. L., Groom, C. R., & Alex, A. (2004). Ligand efficiency: a useful metric for lead selection. https://doi.org/10.1016/S1359-6446(04)03069-7 .\n- Murray et al. (2014). Validity of Ligand Efficiency Metrics. https://doi.org/10.1021/ml500146d .\n- Trott & Olson (2010). AutoDock Vina. https://doi.org/10.1002/jcc.21334 . 점수 함수 문헌은 해석 참고이며, 위 상관 수치는 전부 이 프로젝트 원자료에서 계산했다.\n- Baell & Holloway (2010). New substructure filters for removal of PAINS. https://doi.org/10.1021/jm901137j .\n- RDKit 공식 필터 구현: https://github.com/rdkit/rdkit/blob/master/Code/GraphMol/FilterCatalog/README .\n- Kassis, T., Agarwal, V., He, Y., Patel, D., & Brueckner, A. M. (2026). Scientific Agent Skills. https://doi.org/10.48550/arXiv.2609.00065 . RDKit·Matplotlib 작업 지침을 참고하고 현재 arXiv 메타데이터를 확인했다.']
    (BASE/'README.md').write_text('\n\n'.join(parts)+'\n',encoding='utf-8')
    # Interactive view only switches already specified criteria; no editable arbitrary cutoffs.
    rows=[]
    for r in ranked.itertuples():
        reasons=[]
        rows.append(dict(label=r.candidate_label,id=r.chembl_id,track=r.selection_track,rank=r.LE_rank_20,
            HA=int(r.heavy_atoms),affinity=r.affinity,LE=r.ligand_efficiency_docking,logS=r.pred_logS_professor_log10_mol_L,
            pains=r.PAINS_patterns or '없음',sol=bool(r.pass_logS_ge_neg4),painsPass=bool(r.pass_PAINS),le=bool(r.pass_LE_ge_0p30),
            loose=bool(r.pass_ADMET_loose),normal=bool(r.pass_ADMET_normal),strict=bool(r.pass_ADMET_strict),
            looseFail=r.failed_ADMET_endpoints_loose,normalFail=r.failed_ADMET_endpoints_normal,strictFail=r.failed_ADMET_endpoints_strict))
    document='''<!doctype html><html lang="ko"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>20개 후보 검토 · 확정 전</title><style>
body{font:16px "Malgun Gothic",Arial,sans-serif;color:#18384b;background:#f5f8fa;margin:0}main{max-width:1350px;margin:auto;padding:25px}p{line-height:1.7}h1,h2{color:#154b62}.note{padding:18px;background:#e8f3f3;border-left:5px solid #168a8a}.controls{padding:15px;background:white;display:flex;gap:20px;flex-wrap:wrap;align-items:center}select{font:inherit;padding:6px}.scroll{overflow:auto;background:white}table{border-collapse:collapse;white-space:nowrap;width:100%;font-size:14px}td,th{padding:9px;border-bottom:1px solid #dbe4e8;text-align:right}td:first-child,th:first-child{text-align:left}th{background:#e6eef2}.pass{background:#e4f4ed}.fail{color:#68757e}img{width:100%;height:auto;max-width:1150px;background:white}a{color:#006ca0}#count{font-weight:bold;font-size:20px}details{margin:14px 0}</style></head><body><main>
<h1>크기 편향·LE·PAINS와 고정 기준 검토</h1><p class="note">주 제안: <b>A09 CHEMBL6037818 + B10 CHEMBL4991561</b>. 느슨 단계 예비: B08 CHEMBL5639330. 사용자 확인 전이며 원래 20개 목록은 그대로입니다.</p>
<p>LE = −선정 포즈 affinity / 중원자 수. 실험 자유에너지 대신 도킹 점수를 쓴 대리지표입니다. LE ≥ 0.30을 제안하며 다른 임의 경계는 만들지 않았습니다. ADMET은 승인 약물 2,579개로 보정한 기존 30항목 전체 정책입니다.</p>
<h2>기준 조합 비교</h2><div class="controls"><label><input id="sol" type="checkbox" checked>logS ≥ −4</label><label><input id="pains" type="checkbox" checked>PAINS 제외</label><label><input id="le" type="checkbox" checked>LE ≥ 0.30</label><label>ADMET <select id="level"><option value="none">적용 안 함</option><option value="loose">느슨 · 승인 약물 90% 통과</option><option value="normal">보통 · 75% 통과</option><option value="strict" selected>엄격 · 50% 통과</option></select></label></div><p id="count"></p>
<div class="scroll"><table><thead><tr><th>LE 순위</th><th>후보</th><th>ID</th><th>중원자</th><th>affinity</th><th>LE</th><th>logS</th><th>PAINS 패턴</th><th>현재 조합</th><th>미달 사유</th></tr></thead><tbody id="rows"></tbody></table></div>
<p>기준 변경은 이 화면의 비교에만 반영됩니다. 파일이나 최종 후보를 확정하지 않습니다. 표시된 미달 사유가 겹칠 수 있습니다.</p>
<h2>전체 16,276개 크기–점수 산점도</h2><p>전체 저장 9개 포즈 중 affinity 최저값 기준. Spearman −0.550, Pearson −0.526, 선형 R² 0.277. B01은 중원자 32개·LE 0.4364로, 같은 중원자 수 1,212개 중 affinity 1위입니다. 크기만으로 높은 점수를 설명하기는 어렵지만, 용해도와 ADMET 느슨 기준에 미달합니다.</p>
<a href="figures/affinity_vs_heavy_atoms_best_affinity_all_9.pdf"><img src="figures/affinity_vs_heavy_atoms_best_affinity_all_9.png" alt="전체 16276개 affinity 대 중원자 수"></a>
<details><summary>CNNscore ≥ 0.80의 7,932개로 비교</summary><img src="figures/affinity_vs_heavy_atoms_CNNscore_ge_0p80_best_affinity.png" alt="신뢰도 통과 7932개 크기 관계"></details>
<h2>LE 재순위와 PAINS 매칭 부위</h2><img src="figures/ligand_efficiency_20.png" alt="20개 LE 순위"><img src="figures/pains_matched_patterns.png" alt="3개 분자에서 검출한 4개 PAINS 패턴의 매칭 부위">
<h2>자료</h2><p><a href="README.md">전체 보고서·표·출처</a> · <a href="LE_ranked_20.csv">LE 순위 CSV</a> · <a href="reviewed_20_candidates.csv">20개 전체 검토 CSV</a> · <a href="ADMET_failed_endpoints.csv">ADMET 미달 항목</a> · <a href="proposed_loose.csv">느슨 3개 제안</a> · <a href="proposed_normal.csv">보통 2개 제안</a> · <a href="proposed_strict.csv">엄격 2개 제안</a></p>
</main><script>const DATA=__DATA__;function render(){let pass=[];const level=document.getElementById('level').value;document.getElementById('rows').innerHTML=DATA.map(d=>{let reasons=[];if(document.getElementById('sol').checked&&!d.sol)reasons.push('logS');if(document.getElementById('pains').checked&&!d.painsPass)reasons.push('PAINS');if(document.getElementById('le').checked&&!d.le)reasons.push('LE');if(level!=='none'&&!d[level])reasons.push('ADMET: '+d[level+'Fail']);let ok=reasons.length===0;if(ok)pass.push(d.label);return '<tr class="'+(ok?'pass':'fail')+'"><td>'+d.rank+'</td><td>'+d.label+'</td><td>'+d.id+'</td><td>'+d.HA+'</td><td>'+d.affinity.toFixed(3)+'</td><td>'+d.LE.toFixed(4)+'</td><td>'+d.logS.toFixed(3)+'</td><td>'+d.pains+'</td><td>'+(ok?'통과':'미달')+'</td><td>'+reasons.join(' / ')+'</td></tr>';}).join('');document.getElementById('count').textContent='통과 '+pass.length+' / 20개 · '+pass.join(', ');document.body.dataset.retained=pass.length;}['sol','pains','le','level'].forEach(k=>document.getElementById(k).onchange=render);render();</script></body></html>'''
    (BASE/'index.html').write_text(document.replace('__DATA__',json.dumps(rows,ensure_ascii=False)),encoding='utf-8')
    # Recompute every conjunction and check all filter order permutations give the same IDs.
    for level in LEVELS:
        columns=['pass_logS_ge_neg4','pass_PAINS','pass_LE_ge_0p30','pass_ADMET_'+level]
        expected=set(d.loc[d[columns].all(axis=1),'dock_id'])
        for order in itertools.permutations(columns):
            mask=np.ones(20,dtype=bool)
            for col in order:mask &= d[col].to_numpy()
            assert set(d.loc[mask,'dock_id'])==expected
        proposed=pd.read_parquet(BASE/('proposed_'+level+'.parquet'))
        assert set(proposed.dock_id)==expected and proposed.proposal_only_not_confirmed.all()
    endpoint=pd.read_parquet(BASE/'ADMET_endpoint_decisions_30x20x3.parquet')
    assert len(endpoint)==20*30*3 and not endpoint[['raw_prediction','drugbank_percentile']].isna().any().any()
    for level in LEVELS:
        flags=endpoint[endpoint.level==level].groupby('candidate_label').passed.all()
        assert np.array_equal(flags.loc[d.candidate_label].to_numpy(),d['pass_ADMET_'+level].to_numpy())
    assert np.allclose(d.ligand_efficiency_docking,-d.affinity/d.heavy_atoms,atol=1e-12,rtol=0)
    for name,n in [('best_affinity_all_9',16276),('CNNscore_best_pose',16276),('CNNscore_ge_0p80_best_affinity',7932)]:
        frame=pd.read_parquet(BASE/('population_'+name+'.parquet'));assert len(frame)==n and frame.dock_id.is_unique
    assert all(sha(EXP.parent/p)==h for p,h in summary['source_sha256'].items())
    tracked=['README.md','index.html','reviewed_20_candidates.csv','LE_ranked_20.csv','pains_matches.csv','independent_filter_counts.csv','sequential_filter_counts.csv','proposed_loose.csv','proposed_normal.csv','proposed_strict.csv','figures/affinity_vs_heavy_atoms_best_affinity_all_9.png','figures/ligand_efficiency_20.png','figures/pains_matched_patterns.png']
    write('validation.json',dict(complete=True,checked_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),
        original_inputs_unchanged=True,LE_formula_verified=True,all_20_unique=True,PAINS_positives=3,
        all_1800_endpoint_decisions_verified=True,all_24_filter_orders_per_level_identical=True,
        final_candidates_confirmed=False,proposals_marked_unconfirmed=True,
        source_population_rows=[16276,16276,7932],output_sha256={p:sha(BASE/p) for p in tracked}))
    print('Report and independent validation complete. Proposals: loose 3, normal 2, strict 2. No final confirmation.')

if __name__=='__main__':main()
