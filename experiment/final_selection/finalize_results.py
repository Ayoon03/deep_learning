"""Confirm the user-selected five compounds, trace the real funnel, and preserve raw GNINA poses."""
from pathlib import Path
import datetime,gzip,hashlib,io,json,platform
import numpy as np,pandas as pd
from scipy.stats import rankdata
from rdkit import Chem,rdBase
from rdkit.Chem import FilterCatalog

B=Path(__file__).resolve().parent
E=B.parent
ROOT=E.parent
FC=E/'final_candidates'
SV=E/'solubility_validation'
DOCK=E/'docking_full'
CONFIRMED_LABELS={'A01','A07','A09','A10','B10'}
ADMET_BOUNDARY_EPS=1e-10  # Existing analyze_funnels.py tolerance, not a biological threshold.

def sha(p):
    h=hashlib.sha256()
    with Path(p).open('rb') as f:
        for x in iter(lambda:f.read(4*1024*1024),b''):h.update(x)
    return h.hexdigest()

def save(df,name):
    df.to_csv(B/(name+'.csv'),index=False,encoding='utf-8-sig')
    df.to_parquet(B/(name+'.parquet'),index=False,compression='zstd')

def write(name,obj):
    (B/name).write_text(json.dumps(obj,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')

def compress_bytes(path,data):
    with Path(path).open('wb') as raw:
        with gzip.GzipFile(filename='',fileobj=raw,mode='wb',mtime=0,compresslevel=9) as z:z.write(data)
    assert gzip.decompress(Path(path).read_bytes())==data
    return dict(path=str(Path(path).relative_to(ROOT)).replace('\\','/'),uncompressed_bytes=len(data),compressed_bytes=Path(path).stat().st_size,
        uncompressed_sha256=hashlib.sha256(data).hexdigest(),gzip_sha256=sha(path),roundtrip_bytes_identical=True)

def read_sdf_records(path):
    op=gzip.open if str(path).endswith('.gz') else open
    buf=[]
    with op(path,'rb') as f:
        for line in f:
            buf.append(line)
            if line.strip()==b'$$$$':yield b''.join(buf);buf=[]
    assert not b''.join(buf).strip()

def main():
    for d in ['poses','figures','structures','pockets']: (B/d).mkdir(parents=True,exist_ok=True)
    sources=[SV/'candidates_20_updated_solubility.parquet',SV/'proposed_solubility_policy.json',SV/'approved_2579_same_model_logS.parquet',
        FC/'all_20_candidates.parquet',FC/'review/ADMET_endpoint_decisions_30x20x3.csv',FC/'residue_contacts_5A.parquet',FC/'atom_pairs_5A.parquet',FC/'viewer_data.json',
        E/'admet_ai_full/filter_policy.json',E/'admet_ai_full/reference/drugbank_2579_admet_2_0_1.csv',E/'screen_full/counts_full.csv',
        E/'activity_model/candidate_analysis/threshold_diversity.json',E/'activity_model/candidate_analysis/preparation_audit.json',
        DOCK/'input_membership.parquet',DOCK/'docking_units.parquet',DOCK/'unit_results.parquet',DOCK/'all_pose_metrics.parquet',DOCK/'record_results.parquet',
        E/'docking_analysis/selected_poses_0p8.parquet',E/'receptor/8S9A_A_receptor.pdb',E/'receptor/docking_box.json']
    hashes={str(p.relative_to(ROOT)).replace('\\','/'):sha(p) for p in sources}
    c=pd.read_parquet(sources[0]).sort_values('candidate_label').reset_index(drop=True)
    solpolicy=json.loads((SV/'proposed_solubility_policy.json').read_text())
    threshold=float(solpolicy['logS_threshold'])
    admetpolicy=json.loads((E/'admet_ai_full/filter_policy.json').read_text(encoding='utf-8'))
    levels={x['name']:x for x in admetpolicy['strictness_levels']}
    endpoints=admetpolicy['selected_endpoints'];assert len(endpoints)==30
    decisions=pd.read_csv(FC/'review/ADMET_endpoint_decisions_30x20x3.csv')
    assert len(decisions)==1800
    pct=decisions[decisions.level=='normal'].pivot(index='candidate_label',columns='endpoint',values='drugbank_percentile').loc[c.candidate_label]
    raw=decisions[decisions.level=='normal'].pivot(index='candidate_label',columns='endpoint',values='raw_prediction').loc[c.candidate_label]
    worst=np.max([100-pct[e['endpoint']].to_numpy() if e['preferred_direction']=='높음 선호' else pct[e['endpoint']].to_numpy() for e in endpoints],axis=0)
    params=FilterCatalog.FilterCatalogParams();params.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.PAINS)
    pains=FilterCatalog.FilterCatalog(params)
    mols=[Chem.MolFromSmiles(s) for s in c.model_smiles];assert all(m is not None for m in mols)
    pains_patterns=[';'.join(x.GetDescription() for x in pains.GetMatches(m)) for m in mols]
    hac=np.array([m.GetNumHeavyAtoms() for m in mols]);le=-c.affinity.to_numpy()/hac
    assert np.array_equal(hac,c.heavy_atoms_recomputed)
    assert np.allclose(le,c.ligand_efficiency_docking,atol=1e-12,rtol=0)
    pass_sol=c.professor_pred_logS_recomputed.to_numpy()>=threshold
    pass_pains=np.array([not x for x in pains_patterns])
    pass_le=le>=.30
    pass_normal=worst<=levels['normal']['adverse_percentile_upper_bound']+ADMET_BOUNDARY_EPS
    pass_strict=worst<=levels['strict']['adverse_percentile_upper_bound']+ADMET_BOUNDARY_EPS
    normal=pass_sol&pass_normal&pass_pains&pass_le
    strict=pass_sol&pass_strict&pass_pains&pass_le
    assert set(c.loc[normal,'candidate_label'])==CONFIRMED_LABELS
    assert np.array_equal(normal,c.combined_reference_P25_normal) and np.array_equal(strict,c.combined_reference_P25_strict)
    assert np.all(strict<=normal)
    matrix=c[['candidate_label','chembl_id','dock_id','membership_group','professor_pred_logS_recomputed','professor_approved_2579_percentile','affinity','CNNscore','CNNaffinity']].copy()
    matrix['heavy_atoms']=hac;matrix['ligand_efficiency_docking']=le;matrix['PAINS_patterns']=pains_patterns
    for col,val in [('pass_solubility_P25',pass_sol),('pass_ADMET_normal',pass_normal),('pass_ADMET_strict',pass_strict),('pass_PAINS',pass_pains),('pass_LE_ge_0p30',pass_le),('final_selection_confirmed',normal),('sensitivity_strict',strict)]:matrix[col]=val
    matrix['normal_exclusion_reasons']=[';'.join(k for k,v in [('solubility_P25',pass_sol[i]),('ADMET_normal',pass_normal[i]),('PAINS',pass_pains[i]),('LE',pass_le[i])] if not v) for i in range(20)]
    save(matrix,'decision_matrix_20')
    core=['candidate_label','selection_track','track_rank','chembl_id','all_chembl_ids','dock_id','model_smiles','affinity','CNNscore','CNNaffinity','selected_pose_rank_in_original_CNN_order',
        'membership_group','in_primary','in_similarity_control','max_tanimoto_jh2_447','nearest_JH2_bindingdb_monomer_ids','jh2_mixed_classifier_score',
        'heavy_atoms_recomputed','ligand_efficiency_docking','professor_pred_logS_recomputed','professor_approved_2579_percentile']
    result=c.loc[normal,core].copy()
    result['confirmed_at_utc']=datetime.datetime.now(datetime.timezone.utc).isoformat()
    result['final_selection_confirmed']=True;result['selection_status']='confirmed_by_user'
    result['solubility_threshold_logS']=threshold;result['ADMET_level']='normal'
    result['sensitivity_strict_pass']=strict[normal];result['PAINS_patterns']='';result['PAINS_negative']=True
    result['DrugBank_reference_n']=2579
    result['selected_pose_archive']='poses/final_5_selected_poses.sdf.gz'
    result['all_9_poses_archive']='poses/final_5_all_45_poses.sdf.gz'
    result['selected_pose_record_index']=range(5)
    for endpoint in endpoints:
        ep=endpoint['endpoint']
        result[ep]=raw.loc[result.candidate_label,ep].to_numpy()
        result[ep+'_drugbank_approved_percentile']=pct.loc[result.candidate_label,ep].to_numpy()
    save(result,'final_candidates_5')
    reportcols=['candidate_label','chembl_id','affinity','CNNscore','CNNaffinity','ligand_efficiency_docking','membership_group','max_tanimoto_jh2_447','professor_pred_logS_recomputed',
        'professor_approved_2579_percentile']+[e+'_drugbank_approved_percentile' for e in ['hERG','DILI','AMES','ClinTox','Caco2_Wang','HIA_Hou','Bioavailability_Ma','SR-ATAD5']]
    save(result[reportcols],'final_candidates_5_report')
    sensitivity=result[result.sensitivity_strict_pass].copy();sensitivity['sensitivity_policy']='ADMET_strict; main confirmed selection remains normal'
    save(sensitivity,'sensitivity_strict_4')
    strict_fail=decisions[(decisions.candidate_label.isin(result.candidate_label))&(decisions.level=='strict')&(~decisions.passed)]
    save(strict_fail,'strict_sensitivity_failed_endpoints')
    boundary_rows=[]
    for e in endpoints:
        direction=e['preferred_direction'];high=direction=='높음 선호'
        boundary_rows.append(dict(endpoint=e['endpoint'],direction=direction,operator='>=' if high else '<=',
            normal_percentile_boundary=100-levels['normal']['adverse_percentile_upper_bound'] if high else levels['normal']['adverse_percentile_upper_bound'],
            strict_percentile_boundary=100-levels['strict']['adverse_percentile_upper_bound'] if high else levels['strict']['adverse_percentile_upper_bound'],
            interpretation=e['interpretation'],source_url=e['source_url']))
    save(pd.DataFrame(boundary_rows),'ADMET_30_endpoint_boundaries')
    finaldec=decisions[decisions.candidate_label.isin(result.candidate_label)&decisions.level.isin(['normal','strict'])]
    save(finaldec,'final_5_ADMET_all_endpoint_decisions')

    # Two nominal 75% reference gates are not a joint 75% reference gate.
    ref=pd.read_parquet(SV/'approved_2579_same_model_logS.parquet')
    admetref=pd.read_csv(E/'admet_ai_full/reference/drugbank_2579_admet_2_0_1.csv',keep_default_na=False)
    assert len(ref)==len(admetref)==2579 and ref.id.tolist()==admetref.id.tolist()
    ref_adverse=[]
    for e in endpoints:
        p=rankdata(admetref[e['endpoint']].to_numpy(float),method='average')/2579*100
        ref_adverse.append(100-p if e['preferred_direction']=='높음 선호' else p)
    ref_worst=np.max(ref_adverse,axis=0);ref_sol=ref.professor_pred_logS.to_numpy()>=threshold
    retention=[]
    for name in ['normal','strict']:
        a=ref_worst<=levels[name]['adverse_percentile_upper_bound']+ADMET_BOUNDARY_EPS
        assert int(a.sum())==levels[name]['actual_reference_retained']
        retention.append(dict(ADMET_level=name,reference_n=2579,solubility_P25_pass_n=int(ref_sol.sum()),ADMET_pass_n=int(a.sum()),
            joint_solubility_ADMET_n=int((ref_sol&a).sum()),joint_percent=float(100*np.mean(ref_sol&a)),PAINS_LE_applied_to_reference=False))
    save(pd.DataFrame(retention),'reference_joint_retention')

    # Evidence-backed funnel with explicit branches and changing counting units.
    counts=pd.read_csv(E/'screen_full/counts_full.csv').set_index('stage').n.to_dict()
    member=pd.read_parquet(DOCK/'input_membership.parquet');units=pd.read_parquet(DOCK/'unit_results.parquet')
    eligible=pd.read_parquet(E/'docking_analysis/selected_poses_0p8.parquet')
    assert len(member)==16467 and member.chembl_id.is_unique and len(units)==16279
    assert member.in_primary.sum()==14322 and member.in_similarity_control.sum()==5000
    overlap=int((member.in_primary&member.in_similarity_control).sum());assert overlap==2855
    assert units.status.value_counts().to_dict()=={'success':16276,'failed':3}
    assert len(eligible)==7932 and eligible.dock_id.is_unique
    eligible_ids=int(member.dock_id.isin(eligible.dock_id).sum())
    a=eligible[eligible.cohort=='both'];b=eligible[eligible.max_tanimoto_jh2_447<.4]
    assert len(a)==1884 and len(b)==6322
    old20=pd.read_parquet(FC/'all_20_candidates.parquet')
    for track,pool in [('A',a),('B',b)]:
        top=pool.sort_values(['affinity','chembl_id','dock_id']).head(10)
        assert set(top.dock_id)==set(old20.loc[old20.selection_track==track,'dock_id'])
    rows=[]
    def stage(key,parent,label,n,unit,threshold_text,basis,kind,source,excluded=None):
        rows.append(dict(stage_id=key,parent_stage=parent,stage=label,n=int(n),count_unit=unit,threshold=threshold_text,
            basis_and_limit=basis,evidence_type=kind,source=source,excluded_since_parent=excluded))
    stage('input','', 'ChEMBL 37 입력',counts['input_total'],'ChEMBL ID','전체 chemreps; 헤더 제외','ChEMBL 37 배포 자료 2,897,819행 확인','자료 버전','experiment/screen_full/counts_full.csv')
    stage('valid','input','유효 구조',counts['valid_structure'],'ChEMBL ID','RDKit 파싱 성공 및 중원자 존재','계산 가능한 구조만 유지; 파싱 실패 15개 보존','계산 가능성','experiment/screen_full/counts_full.csv',15)
    stage('source_unique','valid','원본 canonical 구조 중복 제거',counts['valid_unique_structure'],'고유 원본 구조 / 대표 ID','canonical isomeric SMILES 완전 일치 시 첫 행','입체화학을 보존한 정확 중복 제거; 165개 별칭 중복','자료 정합성','experiment/screen_full/README.md',165)
    stage('ro5','source_unique','Ro5 통과',counts['Ro5_pass_unique'],'대표 ChEMBL ID','MW >500, cLogP >5, HBD >5, HBA >10 중 위반 ≤1','Lipinski 경험칙의 네 경계; 위반 1개 허용은 기존 프로젝트 정책. 경구 효능 보장은 아님','문헌 + 기존 정책','experiment/screen_full/README.md',395727)
    stage('predictions','ro5','활성·유사도·ADMET 전체 예측',2501912,'대표 ChEMBL ID','예측만 저장; 이 단계 ADMET 필터 없음','전체 분포·순서 비교를 위해 모두 계산; WT는 교차 확인용','사용자 실행 설계','experiment/admet_ai_full/completion_audit.json',0)
    stage('activity','predictions','주 후보: 혼합 MLP',14466,'ChEMBL ID','jh2_mixed_classifier_score ≥ 0.10','사용자가 확정한 탐색 폭. ≥0.10/0.05/0.01 골격 다양성 비교를 기록; 보정된 활성 확률이나 검증된 생물학적 경계 아님','사용자 설계 선택','experiment/activity_model/candidate_analysis/README.md',2501912-14466)
    stage('organic','activity','주 후보: 금속·무기 제외',14322,'ChEMBL ID','원본에 금속 없음; 부모 구조 탄소 있음; 열거된 단순 무기 탄소 제외','사용자 요청 유기 후보 정의. 금속 반대이온도 제외; 규칙 목록과 144개 사유 보존','화학 범위 정의','experiment/activity_model/candidate_analysis/preparation_audit.json',144)
    stage('control','predictions','병렬 대조군: 유사도 상위',5000,'ChEMBL ID','JH2 447개 기준 최대 Morgan Tanimoto 상위 5,000','사용자 지정 비교 집합 크기. 실현된 최저 유사도 약 0.364706은 순위 결과이며 별도 경계가 아님','사용자 비교 설계','experiment/docking_full/input_manifest.json')
    stage('union','organic + control','주 후보·대조군 합집합',len(member),'ChEMBL ID','합집합; 공통 ID 2,855개 한 번','14,322 + 5,000 − 2,855 = 16,467; 유사도 전용 추가 ID 2,145','집합 연산','experiment/docking_full/input_membership.parquet')
    stage('parent_unique','union','도킹 부모 구조 중복 제거',len(units),'고유 model_smiles 구조','model_smiles 완전 일치; 명시 입체화학·전하 유지','추가 별칭 188개를 같은 구조 결과로 연결; 원본 canonical 중복 제거와 다른 단계','자료 정합성','experiment/docking_full/docking_units.parquet',188)
    stage('docked','parent_unique','준비·도킹 성공',16276,'고유 구조 (16,464 ID)','유효 새 3D 좌표 및 GNINA 결과 존재','3개 준비 실패는 별도 보존. 검증 수용체·22 Å 상자; CNN rescore/exhaustiveness16은 100개 속도시험으로 3일 이내 최고 정밀 조건','실행 성공 + 사용자 시간 제약','experiment/docking_full/completion_audit.json',3)
    stage('pose_quality','docked','포즈 신뢰도 통과',len(eligible),f'고유 구조 ({eligible_ids:,} ID)','9개 중 CNNscore ≥ 0.80인 포즈 ≥1; 그 중 affinity 최저 포즈','재도킹 RMSD 0.771 Å 정답 포즈 CNNscore 0.8034를 참조해 사용자가 0.80 승인. 단일 정답 사례로 전체 정확도를 보장하지 않음','재도킹 참조 + 사용자 선택','experiment/final_candidates/selection_audit.json',16276-len(eligible))
    stage('A_pool','pose_quality','A 갈래: both 집단',len(a),'고유 구조','in_primary 및 in_similarity_control 모두 참','활성·유사도 두 선별법의 공통 집단; 독립 실험 검증은 아님','사용자 선별 설계','experiment/docking_analysis/selected_poses_0p8.parquet')
    stage('B_pool','pose_quality','B 갈래: 낮은 참조 유사도',len(b),'고유 구조','max_tanimoto_jh2_447 < 0.40','사용자가 지정한 신규성 탐색 경계; Morgan r2/2048/chirality 기준이며 특허·문헌 신규성 보장은 아님','사용자 선별 설계','experiment/final_candidates/selection_audit.json')
    stage('A_top10','A_pool','A 점수 우선 검토 목록',10,'고유 구조','affinity 오름차순 상위 10개','사용자 지정 후속 검토 규모. 절대 affinity 합격점은 만들지 않음','사용자 검토 규모','experiment/final_candidates/A_score_priority_top10.parquet',len(a)-10)
    stage('B_top10','B_pool','B 신규성 우선 검토 목록',10,'고유 구조','affinity 오름차순 상위 10개','사용자 지정 후속 검토 규모. 집단 무관; activity_only도 포함','사용자 검토 규모','experiment/final_candidates/B_novelty_priority_top10.parquet',len(b)-10)
    stage('review20','A_top10 + B_top10','두 갈래 검토 목록 합집합',20,'고유 구조','10 + 10; 선택 결과 중복 0','A/B 후보 풀은 겹칠 수 있으나 실제 상위 10개 목록 간 중복 없음','집합 연산','experiment/final_candidates/all_20_candidates.parquet')
    stage('sol','review20','용해도 P25',int(pass_sol.sum()),'고유 구조',f'교수님 예측 logS ≥ {threshold!r}','같은 모델의 승인 참조 2,579개 하위25분위; 1,935개(75.03%) 유지. 두 기준 약물 통과; 사용자 최종 승인','동일 모델 참조 보정','experiment/solubility_validation/proposed_solubility_policy.json',int((~pass_sol).sum()))
    ns=pass_sol&pass_normal
    stage('admet_normal','sol','ADMET 보통',int(ns.sum()),'고유 구조',f"낮음 선호 백분위 ≤ {levels['normal']['adverse_percentile_upper_bound']!r}; 높음 선호 ≥ {100-levels['normal']['adverse_percentile_upper_bound']!r}; 30항목 모두",'승인 참조 1,940/2,579(75.22%)가 30항목을 공동 통과하도록 보정. 맥락 의존 항목 제외; 안전성 인증 아님','승인 참조 공동 보정','experiment/admet_ai_full/filter_policy.json',int(pass_sol.sum()-ns.sum()))
    npass=ns&pass_pains
    stage('pains','admet_normal','PAINS 제외',int(npass.sum()),'고유 구조','RDKit PAINS A+B+C 480개 패턴 일치 0','Baell–Holloway 패턴 기반 간섭 경고; 사용자 제외 승인. 추가 제외 B03(catechol_A); 간섭 실측 확증은 아님','문헌 필터 + 사용자 정책','experiment/final_candidates/review/pains_matches.csv',int(ns.sum()-npass.sum()))
    stage('final','pains','최종 후보 확정',int(normal.sum()),'고유 구조','도킹 LE = −affinity / 중원자 수 ≥ 0.30','사용자가 채택한 관례적 LE 기준으로 크기 편향을 보조 점검. 도킹 에너지 대리지표이며 TYK2 실험 임계값은 아님','문헌 지표 + 사용자 채택','experiment/final_selection/selection_policy.json',int(npass.sum()-normal.sum()))
    stage('strict_sensitivity','sol','민감도: ADMET 엄격 + PAINS + LE',int(strict.sum()),'고유 구조',f"ADMET 낮음 선호 ≤ {levels['strict']['adverse_percentile_upper_bound']!r}; 높음 선호 ≥ {100-levels['strict']['adverse_percentile_upper_bound']!r}; PAINS 0; LE ≥0.30",'승인 참조 1,291/2,579(50.06%) 공동 유지. 보통 최종 5개와 4개 공통; A07만 제외. 주 결론의 후보 수는 5개','사전 기준 민감도 비교','experiment/final_selection/sensitivity_strict_4.csv',int(pass_sol.sum()-strict.sum()))
    save(pd.DataFrame(rows),'final_funnel')

    # Preserve original SDF record bytes, properties and all nine poses for every final compound.
    metrics=pd.read_parquet(DOCK/'all_pose_metrics.parquet')
    m=metrics[metrics.dock_id.isin(result.dock_id)].copy()
    assert len(m)==45 and (m.groupby('dock_id').size()==9).all()
    records={};archive_inputs={}
    for name,g in m.groupby('pose_file'):
        source=DOCK/name
        if not source.exists():source=Path(str(source)+'.gz')
        archive_inputs[str(source.relative_to(ROOT)).replace('\\','/')]=sha(source)
        wanted=set(g.sdf_record_index.astype(int))
        for i,record in enumerate(read_sdf_records(source)):
            if i in wanted:records[(name,i)]=record
        assert all((name,i) in records for i in wanted)
    selected_bytes=[];all_bytes=[];manifest=[];compressions=[]
    for r in result.itertuples():
        sub=m[m.dock_id==r.dock_id].sort_values('rank')
        for p in sub.itertuples():
            record=records[(p.pose_file,int(p.sdf_record_index))]
            with rdBase.BlockLogs():mol=next(Chem.ForwardSDMolSupplier(io.BytesIO(record),removeHs=False,sanitize=False))
            assert mol is not None and mol.GetProp('_Name')==r.dock_id
            assert np.isfinite(mol.GetConformer().GetPositions()).all()
            for col,prop in [('affinity','minimizedAffinity'),('CNNscore','CNNscore'),('CNNaffinity','CNNaffinity')]:
                assert abs(float(mol.GetProp(prop))-getattr(p,col))<1e-7
            chosen=int(p.rank)==int(r.selected_pose_rank_in_original_CNN_order)
            if chosen:
                for col in ['affinity','CNNscore','CNNaffinity']:assert abs(getattr(p,col)-getattr(r,col))<1e-10
                selected_bytes.append(record)
                compressions.append(compress_bytes(B/'poses'/f'{r.candidate_label}_{r.chembl_id}_selected.sdf.gz',record))
            manifest.append(dict(candidate_label=r.candidate_label,chembl_id=r.chembl_id,dock_id=r.dock_id,pose_rank=int(p.rank),
                selected_for_final_table=chosen,all_45_record_index=len(all_bytes),source_pose_file=p.pose_file,source_record_index=int(p.sdf_record_index),
                record_sha256=hashlib.sha256(record).hexdigest(),affinity=p.affinity,CNNscore=p.CNNscore,CNNaffinity=p.CNNaffinity))
            all_bytes.append(record)
    assert len(selected_bytes)==5 and len(all_bytes)==45
    compressions.append(compress_bytes(B/'poses/final_5_selected_poses.sdf.gz',b''.join(selected_bytes)))
    compressions.append(compress_bytes(B/'poses/final_5_all_45_poses.sdf.gz',b''.join(all_bytes)))
    save(pd.DataFrame(manifest),'pose_manifest')
    # Previous 20-pose evidence is newly committed too, as gzip; originals stay on disk.
    historical=[]
    for path in sorted((FC/'poses').glob('*.sdf')):historical.append(compress_bytes(Path(str(path)+'.gz'),path.read_bytes()))
    write('pose_compression_audit.json',dict(final_archives=compressions,historical_20_archives=historical,source_sha256=archive_inputs,
        source_coordinates_changed=False,all_45_original_bytes_preserved=True))
    for file in [FC/'README.md',FC/'index.html']:
        content=file.read_text(encoding='utf-8')
        import re
        content=re.sub(r'(poses/[A-Za-z0-9_]+\.sdf)(?!\.gz)',r'\1.gz',content)
        file.write_text(content,encoding='utf-8')
    contact=pd.read_parquet(FC/'residue_contacts_5A.parquet');contact=contact[contact.candidate_label.isin(CONFIRMED_LABELS)]
    pairs=pd.read_parquet(FC/'atom_pairs_5A.parquet');pairs=pairs[pairs.candidate_label.isin(CONFIRMED_LABELS)]
    save(contact,'residue_contacts_5A');save(pairs,'atom_pairs_5A')
    data=json.loads((FC/'viewer_data.json').read_text(encoding='utf-8'))
    write('viewer_data_5.json',[x for x in data if x['label'] in CONFIRMED_LABELS])
    for r in result.itertuples():
        d=next(x for x in data if x['label']==r.candidate_label)
        (B/'pockets'/f'{r.candidate_label}_{r.chembl_id}_pocket.pdb').write_text(d['pocket_pdb'],encoding='utf-8')
    confirmed_utc=datetime.datetime.now(datetime.timezone.utc).isoformat()
    write('selection_policy.json',dict(status='confirmed_by_user',confirmed_at_utc=confirmed_utc,
        authorization='User explicitly confirmed solubility P25 + ADMET normal + PAINS exclusion + LE >= 0.30; requested commit and push.',
        original_review_pool_n=20,final_n=5,final_labels=result.candidate_label.tolist(),final_chembl_ids=result.chembl_id.tolist(),
        solubility_model='same saved professor model; no refit',solubility_logS_threshold=threshold,solubility_reference_target_retention=.75,
        ADMET_reference_n=2579,ADMET_level='normal',ADMET_joint_target_retention=.75,
        ADMET_max_adverse_percentile=levels['normal']['adverse_percentile_upper_bound'],ADMET_directional_endpoints=30,
        ADMET_boundary_floating_point_tolerance=ADMET_BOUNDARY_EPS,ADMET_tolerance_source='existing experiment/admet_ai_full/analyze_funnels.py',
        context_dependent_endpoints_used=False,PAINS='RDKit A+B+C catalog; no matches',ligand_efficiency_min=.30,
        ligand_efficiency_definition='-selected pose affinity / heavy atom count; docking proxy',CNNscore_min=.80,
        ranking='best affinity among CNNscore >=0.80 poses; original A/B top10 pools retained',
        sensitivity_ADMET_level='strict',sensitivity_n=4,sensitivity_labels=sensitivity.candidate_label.tolist(),
        normal_strict_intersection_n=4,normal_strict_union_n=5,jaccard=.8,removed_in_strict=['A07'],
        reference_retention=retention,clinical_or_experimental_validation_claimed=False))
    assert all(sha(ROOT/p)==h for p,h in hashes.items())
    write('finalization_audit.json',dict(complete=True,created_utc=confirmed_utc,final_n=5,sensitivity_n=4,
        original_20_tables_unchanged=True,all_scientific_source_hashes_unchanged=True,source_sha256=hashes,
        ADMET_30_endpoint_policy_recomputed=True,PAINS_recomputed=True,heavy_atoms_and_LE_recomputed=True,
        pose_records_preserved=45,selected_pose_records=5,source_pose_scores_and_IDs_verified=True,
        input_counts_verified=dict(original_IDs=2897819,Ro5_IDs=2501912,docking_IDs=16467,docking_structures=16279,
            successful_structures=16276,CNNscore_ge_0p80_structures=7932,CNNscore_ge_0p80_IDs=eligible_ids),
        source_membership_correction='B10 is activity_only, not similarity_only; other final candidates are both',
        model_refit=False,new_docking=False,versions=dict(python=platform.python_version(),rdkit=rdBase.rdkitVersion,pandas=pd.__version__)))
    print(result[reportcols].to_string(index=False))
    print('JOINT REFERENCE RETENTION',retention)
    print('A07 strict failures',strict_fail[['endpoint','drugbank_percentile','threshold_percentile']].to_dict('records'))
    print('Finalization complete: 5 final, 4 sensitivity, 45 original poses archived.')

if __name__=='__main__':main()
