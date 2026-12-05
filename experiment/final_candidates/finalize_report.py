"""Validate the requested deliverables and write the Korean selection report."""
from select_candidates import *
from scipy.spatial import cKDTree

def markdown_table(frame,formats=None):
    formats=formats or {}
    lines=['| '+' | '.join(frame.columns)+' |','|'+'|'.join(['---']*len(frame.columns))+'|']
    for row in frame.itertuples(index=False,name=None):
        vals=[]
        for col,val in zip(frame.columns,row):
            if col in formats: val=formats[col](val)
            vals.append(str(val).replace('|','/'))
        lines.append('| '+' | '.join(vals)+' |')
    return '\n'.join(lines)

def main():
    d=pd.read_parquet(BASE/'all_20_candidates.parquet')
    contacts=pd.read_parquet(BASE/'residue_contacts_5A.parquet')
    audit=json.loads((BASE/'selection_audit.json').read_text(encoding='utf-8'))
    browser=json.loads((BASE/'browser_validation/result.json').read_text(encoding='utf-8'))
    assert browser.get('complete') and browser['all_20_switches_passed'] and browser['browser_exceptions']==0
    rec=receptor_atoms();tree=cKDTree(rec[['x','y','z']].to_numpy())
    checks=[]
    for r in d.itertuples():
        prefix=f'{r.candidate_label}_{r.chembl_id}'
        block=(BASE/'poses'/f'{prefix}.sdf').read_text()
        with rdBase.BlockLogs(): mol=Chem.MolFromMolBlock(block,sanitize=True,removeHs=True)
        reference=Chem.MolFromSmiles(r.model_smiles)
        assert mol is not None
        same_graph=Chem.MolToSmiles(mol,isomericSmiles=False)==Chem.MolToSmiles(reference,isomericSmiles=False)
        assert same_graph
        xyz=mol.GetConformer().GetPositions()
        neighbors=tree.query_ball_point(xyz,5.0)
        atom_indices={i for row in neighbors for i in row}
        independently_found=set(rec.loc[sorted(atom_indices),'residue_id'])
        recorded=set(contacts.loc[contacts.candidate_label==r.candidate_label,'residue_id'])
        assert independently_found==recorded
        for p in [BASE/'structures'/f'{prefix}.png',BASE/'structures'/f'{prefix}.svg',
                  BASE/'figures'/f'{prefix}_pocket.png',BASE/'pockets'/f'{prefix}_contacts.csv',
                  BASE/'pockets'/f'{prefix}_5A_residues.pdb']:
            assert p.exists() and p.stat().st_size>100
        checks.append(dict(candidate_label=r.candidate_label,pose_matches_depicted_connectivity=same_graph,
            independently_verified_5A_residues=len(recorded),all_artifacts_exist=True))
    pdf=BASE/'figures/all_20_pocket_contacts.pdf'
    pages=len(re.findall(rb'/Type\s*/Page\b',pdf.read_bytes()));assert pages==20
    assert len(list(sdf_records(BASE/'poses/all_20_selected_poses.sdf')))==20
    assert all(sha(EXP/p)==h for p,h in audit['source_sha256'].items())
    # A and B are selected independently: overlap is reported, not forcibly removed.
    selected=pd.read_parquet(ANALYSIS/'selected_poses_0p8.parquet').sort_values(['affinity','chembl_id','dock_id'])
    assert d[d.selection_track=='A'].dock_id.tolist()==selected[selected.cohort=='both'].head(10).dock_id.tolist()
    assert d[d.selection_track=='B'].dock_id.tolist()==selected[selected.max_tanimoto_jh2_447<.4].head(10).dock_id.tolist()
    parts=['# TYK2 JH2 최종 후보: 점수 우선 A / 신규성 우선 B',
        '사용자가 승인한 CNNscore ≥ 0.80 및 두 선별 규칙으로 각각 10개를 선정했다. 총 20개 고유 구조이며 목록 간 중복은 없다. 여기서 최종 후보란 이 계산 단계의 후속 검토 목록이며, 실험적 활성·선택성 또는 안전성이 검증된 분자라는 뜻은 아니다.',
        '[표·구조·회전 가능한 3D 포켓 통합 보기](index.html) · [A 전체 값 CSV](A_score_priority_top10.csv) · [B 전체 값 CSV](B_novelty_priority_top10.csv) · [20개 합본 CSV](all_20_candidates.csv)',
        '## 선별 규칙과 단위',
        '- 분자별 저장된 9개 포즈에서 CNNscore ≥ 0.80인 포즈를 먼저 고르고, 그 안에서 affinity 최솟값의 포즈를 선택했다. 세 도킹 점수는 모두 그 동일 포즈의 값이다. 원래 CNNscore 순서의 포즈 번호도 CSV에 보존했다.\n- A: 두 선별 방법 공통 `both` 집단 1,884개에서 affinity 오름차순 상위 10개.\n- B: 집단에 관계없이 최대 Tanimoto < 0.4인 6,322개에서 affinity 오름차순 상위 10개. B를 A와 강제로 분리하지 않았으며, 독립적으로 선별한 결과 중복이 0개였다.\n- affinity 동점이면 ChEMBL ID, dock_id 순서로 정했다. 구조 중복은 dock_id 단위로 한 번만 포함하고 모든 ChEMBL 별칭은 `all_chembl_ids`에 보존했다.\n- 최대 Tanimoto의 참조는 기존 JH2 활성 447개이며 Morgan 반지름 2, 2048비트, includeChirality=True이다. 20개 모두 재계산하여 기존 저장값과 최대 차이 1.43e-8 이내임을 확인했다. 최근접 BindingDB monomer ID와 SMILES도 저장했다.\n- 신규성은 이 447개 참조 집합에 대한 낮은 구조 유사도를 뜻한다. 모든 알려진 억제제, 문헌 또는 특허에 대한 신규성을 조사한 것은 아니다.\n- affinity 단위는 kcal/mol(낮을수록 선호), CNNaffinity는 예측 pK(높을수록 선호), CNNscore는 포즈 품질 점수다. CNNscore는 선별 경계로만 사용했다.\n- 용해도는 교수님 방식으로 학습한 기존 모델의 예측 log10(mol/L)이며 높을수록 더 잘 녹는 방향이다. 용해도·ADMET을 필터나 순위 결정에 사용하지 않았다.',
        '## 후보 목록']
    labels={'candidate_label':'후보','chembl_id':'ID','affinity':'affinity','CNNscore':'CNNscore','CNNaffinity':'CNNaffinity',
        'membership_group':'집단','max_tanimoto_jh2_447':'최대 Tanimoto','pred_logS_professor_log10_mol_L':'예측 logS'}
    for track,title in [('A','A — 점수 우선'),('B','B — 신규성 우선')]:
        part=d[d.selection_track==track]
        tab=part[list(labels)].rename(columns=labels)
        parts.extend(['### '+title,markdown_table(tab,{c:lambda v:f'{v:.4f}' for c in ['affinity','CNNscore','CNNaffinity','최대 Tanimoto','예측 logS']}),
            f'[10개 구조 그림 PNG](figures/{track}_structures_10.png) · [벡터 SVG](figures/{track}_structures_10.svg) · [선택된 10개 포즈 SDF](poses/{track}_selected_10_poses.sdf)'])
    parts.extend(['## 주요 ADMET 백분위',
        '기존 ADMET-AI 2.0.1 전체 Ro5 예측에서 가져온 승인 약물 2,579개 참조 백분위다. 높은 백분위는 해당 원점수가 크다는 뜻이다. 독성 항목은 낮을수록, 아래 흡수 항목은 높을수록 선호한다. 이는 실험적 위험률·흡수율이나 안전성 인증 기준이 아니다. 현재는 값만 붙였다.',
        '아래 표에는 핵심 6항목을 표시했다. 전체 CSV/Parquet와 HTML에는 ClinTox, Pgp_Broccatelli, CYP3A4_Veith, CYP2D6_Veith, Solubility_AqSolDB를 포함한 11개 endpoint의 원점수와 백분위가 모두 있다.'])
    ep6={'hERG':'hERG ↓','DILI':'DILI ↓','AMES':'AMES ↓','Caco2_Wang':'Caco-2 ↑','HIA_Hou':'HIA ↑','Bioavailability_Ma':'경구 생체이용률 ↑'}
    for track in ['A','B']:
        tab=d[d.selection_track==track][['candidate_label','chembl_id']+[e+'_drugbank_approved_percentile' for e in ep6]].copy()
        tab.columns=['후보','ID']+list(ep6.values())
        parts.extend(['### '+track+' 백분위',markdown_table(tab,{c:lambda v:f'{v:.1f}' for c in ep6.values()})])
    parts.extend(['판정 방향: hERG·DILI·AMES·ClinTox는 낮은 독성 점수/백분위 선호, Caco-2·HIA·Bioavailability·Solubility는 높은 값 선호. Pgp 및 CYP2D6/CYP3A4 항목은 **억제** 예측이며 여기서는 상호작용 위험 관점에서 낮은 값 선호로 표시했다. 기질 예측과 혼동하지 않는다. [전체 방향표](ADMET_endpoint_directions.csv)',
        '## 포켓 접촉: 5 Å 이내 잔기',
        '수용체는 실제 도킹에 사용한 `8S9A_A_receptor.pdb`(무수소, chain A)다. 선택된 도킹 포즈의 원래 좌표를 그대로 사용했다. 리간드와 단백질의 **중원자 쌍 중 하나라도 유클리드 거리 ≤ 5.0 Å**이면 해당 잔기를 포함했다. 잔기별 최소 거리와 가장 가까운 원자 쌍, 5 Å 이내 모든 원자 쌍을 저장했다. pocket PDB에는 접촉 잔기의 모든 중원자를 넣었으므로 일부 원자는 리간드에서 5 Å보다 멀 수 있다.',
        '이는 거리 기반 접촉/근접 분석이다. 수소결합·염다리·π 상호작용 등의 종류를 각도, 전하, 양성자화까지 검증해 지정한 결과가 아니다. 그림의 주황 점선도 수소결합 표시가 아니다. 3D 그림은 보는 각도만 바꾸었으며 좌표는 움직이지 않았다.',
        f'총 {len(contacts):,}개의 후보–잔기 접촉과 {audit["contact_atom_pair_rows"]:,}개의 중원자 쌍을 기록했다. 후보별 접촉 잔기는 {int(d.n_contact_residues.min())}~{int(d.n_contact_residues.max())}개이다.'])
    contact_summary=[]
    for r in d.itertuples():
        near=contacts[contacts.candidate_label==r.candidate_label].nsmallest(3,'min_distance_A')
        contact_summary.append({'후보':r.candidate_label,'ID':r.chembl_id,'접촉 잔기 수':r.n_contact_residues,
            '가장 가까운 3개 (Å)':'; '.join(f'{n.residue_id} {n.min_distance_A:.2f}' for n in near.itertuples())})
    parts.extend([markdown_table(pd.DataFrame(contact_summary)),
        '[20쪽 개별 포켓 그림 PDF](figures/all_20_pocket_contacts.pdf) · [전체 접촉 잔기 히트맵](figures/all_20_residue_contact_heatmap.png) · [잔기별 거리 CSV](residue_contacts_5A.csv) · [모든 원자 쌍 CSV](atom_pairs_5A.csv) · [잔기별 접촉 빈도](residue_contact_frequency.csv)',
        '개별 구조 PNG/SVG는 `structures/`, 선택 포즈 SDF는 `poses/`, 5 Å 접촉 잔기 PDB와 개별 거리 CSV는 `pockets/`, 개별 포켓 PNG는 `figures/`에 있다. `index.html`에서 각 후보 자료로 연결된다.',
        '## 검증과 재현',
        '20개 모두 저장 SDF의 이름·세 점수가 원본 지표와 일치한다. 0.80 통과 포즈 중 최소 affinity 선택, A/B 선별 규칙, 구조 고유성, 447개 참조 유사도, 필수 주석 무누락을 확인했다. SDF와 2D SMILES의 원자 연결성이 일치하며, 별도의 KD-tree 거리 계산으로 20개의 접촉 잔기 집합을 모두 재검증했다. 원본 파일 SHA-256은 변경되지 않았다. 추가 도킹, 모델 학습 또는 ADMET/용해도 추론은 하지 않았다.',
        '3D 뷰어는 3Dmol.js 3.0.0의 로컬 사본을 사용한다. 분자 자료는 HTML에 포함되며 외부 서버에 보내지 않는다. 별도의 headless Edge에서 20개 후보 전환·잔기 표·리간드 원자 표시를 검증했고 JavaScript 예외는 0개였다. 브라우저에서 WebGL이 지원되지 않으면 PNG/PDF를 사용할 수 있다.',
        f'소프트웨어: Python {audit["versions"]["python"]}, RDKit {audit["versions"]["rdkit"]}, pandas {audit["versions"]["pandas"]}. GNINA는 기존 실행 v1.3.3의 저장 결과다. 전체 생성 코드는 select_candidates.py, make_visuals.py, finalize_report.py이며 검증 기록은 selection_audit.json 및 validation.json에 있다.',
        '## 출처',
        '- 기존 프로젝트 ChEMBL 37/BindingDB JH2 447개, 저장 GNINA 포즈, 교수님 용해도 예측, ADMET-AI 전체 예측을 재사용했다. 원본 경로와 해시는 selection_audit.json에 있다.\n- RDKit: https://www.rdkit.org/ . 2D 그림은 원래 model_smiles의 결합과 입체화학을 사용했다.\n- 3Dmol.js: https://github.com/3dmol/3Dmol.js . 브라우저 번들·라이선스·다운로드 URL/버전/해시는 assets/에 보관했다. 공식 빌드 URL의 HTTP 403 이후 jsDelivr의 npm 배포본을 받아 로컬에 고정했다.\n- McNutt et al. (2021), GNINA 1.0. https://doi.org/10.1186/s13321-021-00522-2 .\n- Kassis, T., Agarwal, V., He, Y., Patel, D., & Brueckner, A. M. (2026). Scientific Agent Skills: A Library of Procedural Knowledge for Research Agents. https://doi.org/10.48550/arXiv.2609.00065 . RDKit 작업 지침을 참고했으며 현재 arXiv 메타데이터를 확인했다.'])
    (BASE/'README.md').write_text('\n\n'.join(parts)+'\n',encoding='utf-8')
    outputs=[BASE/'README.md',BASE/'index.html',BASE/'all_20_candidates.csv',BASE/'A_score_priority_top10.csv',BASE/'B_novelty_priority_top10.csv',BASE/'residue_contacts_5A.csv',BASE/'figures/A_structures_10.png',BASE/'figures/B_structures_10.png',pdf,BASE/'figures/all_20_residue_contact_heatmap.png']
    validation=dict(complete=True,validated_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),
        A_n=10,B_n=10,unique_n=20,overlap_n=0,all_selection_rules_verified=True,
        CNNscore_min=float(d.CNNscore.min()),B_max_Tanimoto=float(d.loc[d.selection_track=='B','max_tanimoto_jh2_447'].max()),
        missing_required_annotations=0,additional_ADMET_solubility_filtering=False,
        residue_sets_verified_by_independent_KDTree=True,pose_structures_match_depictions=True,
        pocket_pdf_pages=pages,interactive_viewer_all_20_verified=True,checks=checks,
        source_hashes_unchanged=True,output_sha256={str(p.relative_to(BASE)):sha(p) for p in outputs})
    write_json('validation.json',validation)
    print(json.dumps({k:v for k,v in validation.items() if k not in ['checks','output_sha256']},ensure_ascii=False))

if __name__=='__main__':main()
