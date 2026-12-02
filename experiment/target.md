# 인간 TYK2 JH2 알로스테릭 포켓 — 판상 건선

2026-11-30 브라우저에서 직접 확인

작성/조회일: 2026-11-30. 대상은 **Homo sapiens TYK2, UniProt P29597, Ensembl ENSG00000105397, taxon 9606**이다. 목표 조절 방향은 **억제(inhibition)**이며, 선택한 도킹 구조는 **8S9A, author chain A**, 기준 리간드는 **ZSB, author residue A901 (TAK-279)**이다.

## 1. 질병–표적 근거와 조절 방향

| 출처 | 확인한 근거 | 해석 및 범위 | 근거 URL |
|---|---|---|---|
| Open Targets Platform | TYK2의 associated diseases에 `psoriasis`와 `psoriasis vulgaris`가 모두 나타난다. 표적 페이지의 Ensembl/UniProt 식별자는 ENSG00000105397/P29597이다. | 건선–TYK2 연관을 지지한다. 상위 범주의 건선과 판상/보통 건선은 구분한다. 연관 목록만으로 억제 방향이나 인과관계를 결정하지 않는다. | [TYK2 disease associations](https://platform.opentargets.org/target/ENSG00000105397/associations) |
| UniProt reviewed record | TYK2는 cytokine/type I interferon 신호의 비수용체 티로신 키나아제이며 IFNAR1·IL12RB1 등의 수용체와 연결되어 STAT 신호를 조절한다. | 염증 신호 조절 표적이라는 생물학적 근거. UniProt의 직접 질병 주석은 immunodeficiency 35이며, 이를 판상 건선의 직접 질병 주석이라고 해석하지 않는다. | [P29597](https://www.uniprot.org/uniprotkb/P29597/entry), [조회한 JSON](https://rest.uniprot.org/uniprotkb/P29597.json) |
| UniProt variant/domain annotations | I684S=`rs12720356`, P1104A=`rs34536443`를 기록한다. Protein kinase 1은 589–875, protein kinase 2는 897–1176이다. | JH2/JH1 위치와 인간 변이의 식별을 뒷받침한다. 변이의 건선 보호 효과는 아래 일차 연구로 별도 확인했다. | [P29597 features](https://www.uniprot.org/uniprotkb/P29597/entry) |
| 인간 유전학·기능 연구 | 건선 보호 관련 TYK2 I684S 변이는 피부 귀소성 memory T 세포의 IL-12 유도 pSTAT4 반응을 약화시킨다. | TYK2 신호 감소가 건선 보호와 일치하므로 **억제 방향**을 지지한다. | [Enerbäck et al., 2018](https://www.nature.com/articles/s41598-018-25282-2), [PMID 29728633](https://pubmed.ncbi.nlm.nih.gov/29728633/) |
| 환자 대상 약리·임상 연구 | Deucravacitinib 투여에서 IL-23/Th17·type I IFN 경로 지표 감소와 건선 병변 개선이 함께 관찰되었다. | 억제 방향의 약리학적 근거를 보강한다. | [PMID 34767869](https://pubmed.ncbi.nlm.nih.gov/34767869/), [판상 건선 phase 2 분석](https://pmc.ncbi.nlm.nih.gov/articles/PMC11480296/) |
| JH2 결합 구조 연구 | TAK-279 및 BMS-986165 연구는 TYK2 pseudokinase JH2를 표적으로 하는 억제 전략을 보고한다. | 이번 포켓은 JH2의 리간드 결합 포켓이다. 촉매 JH1에 대한 조절 효과가 알로스테릭 억제이며, JH1 ATP 포켓 도킹과 구분한다. | [TAK-279 원논문](https://doi.org/10.1021/acs.jmedchem.3c00600), [BMS-986165 원논문](https://doi.org/10.1021/acs.jmedchem.9b00444) |

**Open Targets 확인 범위:** 웹 검색에 색인된 Open Targets 원본 표적 페이지에서 연관 목록을 확인했다. GraphQL `https://api.platform.opentargets.org/api/v4/graphql`에 TYK2 association/search 쿼리를 요청했으나 이 환경의 DNS 조회가 실패했다. 따라서 최신 association score, datasource별 점수, 전체 evidence record 수나 플랫폼이 부여한 direction-of-effect를 확인했다고 주장하지 않는다. 위의 인간 유전학·약리 논문은 별도 일차 근거이며, Open Targets API에서 내려받은 evidence라고 표기하지 않았다. UniProt JSON 및 PDB 좌표는 실제 다운로드에 성공했다.

**결론:** 판상 건선의 염증성 TYK2 신호를 낮추기 위해 **JH2 결합에 의한 TYK2 억제**를 목표로 한다. 완전 유전자 결핍과 약리학적 부분 억제는 동일하지 않다. 도킹 점수 자체는 억제 활성·선택성·임상 효능을 입증하지 않는다.

## 2. RCSB 구조 비교와 선정

| 항목 | 8S9A | 6NZP |
|---|---|---|
| 인간 TYK2 JH2 여부 | 예, P29597의 575–869 구간 | 예, P29597의 575–869 구간 |
| Wild type 여부 | RCSB Mutation(s): No. native 295 aa가 현재 UniProt 해당 구간과 일치 | RCSB Mutation(s): No. native 295 aa가 현재 UniProt 해당 구간과 일치 |
| 구성체 주의사항 | JH2 절편 295 aa; full-length TYK2가 아님 | JH2 절편 + N말단 22 aa tag, 총 317 aa; full-length가 아님 |
| 단백질 사슬(author ID) | A, B, C | A, B |
| 공결정 억제제 | **ZSB — TAK-279 (NDI-034858)** | **LB7 — compound 11 / BMS-986165(deucravacitinib) 연구의 리간드** |
| 리간드 author 위치 | A901, B901, C901 | A901, B901 |
| 결정학적 방법 / 해상도 | X-ray / **1.83 Å** | X-ray / **2.35 Å** |
| R-free(depositor) | 0.224 | 0.238 |
| 구조 출처 | [RCSB 8S9A](https://www.rcsb.org/structure/8S9A) | [RCSB 6NZP](https://www.rcsb.org/structure/6NZP) |

6NZP의 LB7 component는 비중수소화 N-methyl 형태로 기록되어 있다. 문헌의 BMS-986165와 연결되는 구조이지만, 승인 약물의 N-CD3 동위원소 표기까지 PDB component에 그대로 보존되었다고 가정하지 않는다. [LB7 component](https://www.rcsb.org/ligand/LB7), [deucravacitinib의 동위원소 구조](https://gsrs.ncats.nih.gov/ginas/app/beta/substances/N0A21N6RAU).

**추천: 8S9A A 사슬.** 두 후보 모두 목적에 맞는 native TYK2 JH2이지만 8S9A는 더 높은 해상도와 낮은 R-free를 가진다. A 사슬은 같은 entry의 B/C보다 결손 잔기 수가 적고(31/32/34), 리간드 평균 B-factor도 약간 낮다(22.51/23.12/23.35 Å²). A 사슬의 ZSB는 heavy atom 34개, occupancy 1.0으로 관측된다. 단일 JH2 포켓 도킹에는 A 사슬을 사용하며 다른 결정 사슬은 제거했다. 이는 구조 품질과 이번 목적을 기준으로 한 선정이며, 특정 scaffold에 대한 결합 적합성 보장은 아니다.

## 3. 포켓 주변 결손 잔기 점검

분석 파일은 다운로드한 mmCIF의 `_pdbx_unobs_or_zero_occ_residues`, `_pdbx_unobs_or_zero_occ_atoms`, `_atom_site`이다. **포켓 주변**은 같은 사슬의 공결정 리간드 heavy atom에서 최소 거리 ≤5 Å인 관측 단백질 잔기로 정의했다. 결손 잔기는 좌표가 없으므로 직접 거리를 계산할 수 없다. 아래 거리는 결손 구간 양끝에서 바로 인접한 **관측 잔기의 heavy atom–리간드 최소 거리**이며 결손 잔기 자체의 거리가 아니다.

| 구조·사슬 | 관측되지 않은 author residue 구간 | 결손 구간별 가장 가까운 관측 경계 거리(Å, 같은 순서) | ≤5 Å 관측 포켓 잔기의 보고된 결손 원자 |
|---|---|---|---|
| **8S9A A** | 575–576; 611–634; 786–789; 869 | 24.43; **16.29**; 21.25; 28.58 | 없음 |
| 8S9A B | 575–577; 611–633; 786–789; 868–869 | 22.54; 16.47; 21.04; 25.40 | 없음 |
| 8S9A C | 575–577; 610–634; 786–789; 868–869 | 22.33; 16.28; 21.23; 25.25 | 없음 |
| 6NZP A | 553–579; 610–635; 787–791 | 14.87; 15.13; 20.01 | 없음 |
| 6NZP B | 553–579; 611–634; 786–790; 869 | 15.51; 16.51; 19.29; 28.53 | 없음 |

6NZP의 553–574는 발현 tag 번호이며 인간 TYK2의 해당 위치 잔기를 의미하지 않는다. 구성체 밖의 TYK2 잔기(JH1 등)는 결정에서 미관측된 잔기와 별도로 구분한다. 선정한 A 사슬에는 포켓과 인접한 결손 경계가 확인되지 않았으나, 특히 긴 미관측 루프의 실제 위치를 좌표 없이 완전히 배제할 수는 없다. 결손 루프를 임의로 모델링하지 않았다.

8S9A A의 ≤5 Å 포켓 잔기(24개): L595, G596, Q597, G598, T599, T601, V603, V640, K642, T687, E688, Y689, V690, E691, H692, G693, P694, V697, R700, R738, N739, L741, S758, D759. 관측된 포켓 원자와 보고된 결손 원자 목록의 교차검사를 통과했다. 사슬별 거리와 전체 결과는 [structure_audit.json](structure_audit.json)에 저장했다.

## 4. 저장 파일 및 수용체 처리

| 파일 | 내용 |
|---|---|
| [sources/8S9A.cif](sources/8S9A.cif), [sources/8S9A.pdb](sources/8S9A.pdb) | 다운로드한 원본 복합체, 좌표·헤더 보존 |
| [sources/6NZP.cif](sources/6NZP.cif), [sources/6NZP.pdb](sources/6NZP.pdb) | 비교용 원본 복합체 |
| [receptor/8S9A_A_receptor.pdb](receptor/8S9A_A_receptor.pdb) | A 사슬 단백질 heavy atom만 남긴 수용체, 264 잔기 / 2,093 원자 |
| [receptor/8S9A_A_receptor_h.pdb](receptor/8S9A_A_receptor_h.pdb) | pH 7.4 수소 추가 수용체, 264 잔기 / 4,186 원자(수소 2,092개 포함) |
| [receptor/8S9A_ZSB_A901.pdb](receptor/8S9A_ZSB_A901.pdb) | 공결정 리간드 ZSB A901, 원본 결정 좌표 |
| [receptor/8S9A_ZSB_A901.sdf](receptor/8S9A_ZSB_A901.sdf) | 같은 포즈의 34 heavy atom; mmCIF component bond order 사용 |
| [receptor/docking_box.json](receptor/docking_box.json), [receptor/docking_box.txt](receptor/docking_box.txt) | 탐색 상자 좌표·크기·계산 규칙 |
| [receptor/preparation_audit.json](receptor/preparation_audit.json) | 준비 방법, 검증 결과, 파일 SHA-256 |

수용체에서 물, ZSB와 기타 모든 비단백질 성분, 다른 사슬, 결정에 포함된 수소를 제거했다. Alternate location은 원자별 최고 occupancy를 채택하고 동률이면 blank/A를 우선했다. 단백질과 리간드의 좌표 이동·회전·최적화는 하지 않았다. SDF는 결정의 원자명에 따라 결합 차수를 연결했고 일반 입체화학을 3D에서 부여했다. 새로운 conformer나 ideal ligand 좌표로 대체하지 않았다.

위 좌표 보존 설명은 원본 heavy-atom 수용체와 리간드 추출 단계에 해당한다. 리간드 SDF를 다시 읽어 heavy atom 수와 원본 좌표 일치를 검증했다.

### pH 7.4 수소 추가 업데이트

**PDB2PQR 3.8.0 + PROPKA 3.5.1**을 사용해 pH **7.4**의 protonation 상태를 예측하고 AMBER force field/naming으로 수소를 추가했다. 결과는 `8S9A_A_receptor_h.pdb`이며 **수소 2,092개 추가**, heavy atom 2,094개, 총 4,186개 원자다. 원본 `8S9A_A_receptor.pdb`는 삭제·수정하지 않았으며 처리 전후 SHA-256이 `046da53b75e996b11b29f772b04717d952d2bb19e5d6e3f0fa0dc02591a0341c`로 일치한다.

PDB2PQR가 관측 C말단 ARG868에 **OXT 1개**를 보완했다. 수소결합 최적화에서 포켓 밖 HIS667, GLN816, HIS825, GLN840의 heavy atom 12개가 국소적으로 이동했다(최대 2.3871 Å). 원본 heavy atom은 하나도 제거되지 않았고, 기존 ≤5 Å 포켓 heavy atom 좌표는 그대로다. 전체 좌표계의 이동·회전은 없으므로 탐색 상자 중심은 유지된다. AMBER 명명에 따라 HIS가 HID/HIE로 기록되며 세부 목록은 감사 파일에 있다.

관측 chain 끝 SER577/ARG868을 말단으로 처리했으며 결손 루프는 복원하지 않았다. PROPKA는 내부 결손 경계 GLN635/SER790의 backbone-N interaction atom 경고를 냈다. 이 위치는 위 거리 분석상 포켓 밖이지만, 불완전한 절편에 대한 protonation 예측이라는 한계는 남는다. 전체 로그는 [protonation_pH7_4.log](receptor/protonation_pH7_4.log), 도구 버전·명령·추가 수소 수·측쇄 변경·원본 보존 검증은 [preparation_audit.json](receptor/preparation_audit.json)에 기록했다. [PDB2PQR 사용 문서](https://pdb2pqr.readthedocs.io/en/latest/using/index.html).

재현 명령(실행 위치 `experiment/receptor`):

```text
python -m pdb2pqr --ff=AMBER --ffout=AMBER --keep-chain --titration-state-method=propka --with-ph=7.4 --nodebump --pdb-output=8S9A_A_receptor_h.pdb 8S9A_A_receptor.pdb 8S9A_A_receptor_h.pqr
```

보조 PQR에는 AMBER 전하·반지름을 저장했지만 PDB에는 전하·반지름이 포함되지 않는다. PDBQT 변환과 도킹 엔진별 atom typing은 아직 수행하지 않았다. [protonate_receptor.py](protonate_receptor.py)로 처리와 감사 기록을 재현할 수 있다.

### 말단 보완·표준 명명 사본·재도킹 비교 목록

감사 기록의 모호한 `missing_atoms_or_loops_built` 필드를 제거하고 다음처럼 분리했다. **복원한 것은 ARG868의 말단 OXT 원자 1개뿐이며, 결손 루프는 복원하지 않았다.**

```json
{
  "terminal_atoms_rebuilt": true,
  "missing_loops_rebuilt": false
}
```

`8S9A_A_receptor_h_std.pdb`는 AMBER 버전의 **잔기명 필드(PDB 18–20열)만** 변경한 사본이다. A 사슬의 HID 9개, HIE 3개를 HIS로 바꿨다. 모든 원자 이름·수소 2,092개·좌표·원자 순서 및 나머지 바이트가 그대로임을 비교 검증했다. 원본과 AMBER 파일의 SHA-256도 유지된다. HIS라는 이름으로 통일해도 명시적 수소가 나타내는 tautomer/protonation 상태는 변하지 않는다. 도킹 도구가 이후 수소를 다시 생성하는 경우에는 이 상태가 유지되는지 별도로 확인해야 한다.

| 변경 | A 사슬 잔기 번호 |
|---|---|
| HID → HIS | 582, 648, 649, 669, 674, 692, 705, 825, 831 |
| HIE → HIS | 594, 667, 732 |

재도킹 검증 입력 목록은 아래와 같으며, 기계 판독용 목록은 [redocking_receptors.csv](receptor/redocking_receptors.csv)에 저장했다. 감사 기록의 `standard_naming_copy`에는 잔기별 변경과 보존 검증을, `redocking_receptors`에는 세 파일과 해시를 기록했다.

| 비교 조건 | 파일 | 원자 수 | 수소 수 |
|---|---|---:|---:|
| 수소 없음 | [8S9A_A_receptor.pdb](receptor/8S9A_A_receptor.pdb) | 2,093 | 0 |
| AMBER 명명 수소 | [8S9A_A_receptor_h.pdb](receptor/8S9A_A_receptor_h.pdb) | 4,186 | 2,092 |
| 표준 명명 수소 | [8S9A_A_receptor_h_std.pdb](receptor/8S9A_A_receptor_h_std.pdb) | 4,186 | 2,092 |

세 조건 모두 같은 원본 좌표계와 아래 22 Å 탐색 상자를 사용한다. 수소 없음 조건과 수소 추가 조건 사이에는 OXT 보완·일부 측쇄 최적화 차이도 있으므로 순수한 수소 효과만의 비교는 아니다. 두 수소 추가 조건 사이의 차이는 잔기 이름뿐이다. 이 단계에서는 **비교 목록만 준비했으며 재도킹은 실행하지 않았다**. 재현 스크립트: [standardize_receptor.py](standardize_receptor.py); 수소 추가를 다시 실행한 뒤 이 스크립트를 실행하면 사본과 목록·감사 기록을 갱신할 수 있다.

## 5. 공결정 리간드 기반 탐색 상자

기준은 **8S9A / ZSB / author chain A / residue 901**, 수소를 제외한 34개 원자다. RCSB mmCIF의 해당 ligand label asym ID와 author chain ID는 서로 다른 개념이므로 추출에는 author chain A와 residue 901을 함께 사용했다. 모든 값은 원본 결정 좌표계의 **Å** 단위다.

축별 최소/최대 좌표로 bounding box를 만들고, **중심은 기존 `center = (min + max) / 2` 그대로 유지**했다. 수정한 크기 계산식은 `size = max(22.0, ceil(((max − min) + 2×5.0)×10)/10)`을 각 축에 적용한다. 즉 각 면의 기본 5 Å 여유와 0.1 Å 단위 올림을 유지하되 모든 축에 **최소 22 Å**를 보장한다. 여유 및 최소 크기는 이번 도킹 준비 설정값이며 데이터베이스 제공값은 아니다.

**변경 이유:** 사용자 지적대로 MW ≤500 후보도 긴 축이 15–18 Å에 이를 수 있으므로, 기존 Z 크기 16.2 Å는 자세·방향 탐색을 제한할 수 있다. 따라서 기존 `(21.6, 21.1, 16.2)` Å를 **`(22.0, 22.0, 22.0)` Å**로 확대했다. 분자량만으로 최대 분자 길이를 보장할 수는 없으며, 22 Å는 요청한 최소 탐색 범위다. 변경 전 값, 변경 이유와 최소 크기를 `docking_box.json`에도 기록하고 `docking_box.txt`를 동기화했다.

| 값 | X | Y | Z |
|---|---:|---:|---:|
| 리간드 최소 좌표 | 3.604 | -41.833 | 23.498 |
| 리간드 최대 좌표 | 15.115 | -30.748 | 29.614 |
| 리간드 범위(max−min) | 11.511 | 11.085 | 6.116 |
| **탐색 상자 중심** | **9.3595** | **-36.2905** | **26.5560** |
| 기존 탐색 상자 크기 | 21.6 | 21.1 | 16.2 |
| **수정된 탐색 상자 크기** | **22.0** | **22.0** | **22.0** |

```text
center_x = 9.3595
center_y = -36.2905
center_z = 26.5560
size_x = 22.0
size_y = 22.0
size_z = 22.0
```

위 중심은 bounding-box 중점이며, 원자 좌표 평균인 centroid `(8.6790, -37.1369, 26.0298)`와 다르다. 모든 리간드 heavy atom이 상자 안에 들어가는지 검증했다. 수용체를 이동하거나 다른 사슬/구조로 교체하면 상자를 다시 계산해야 한다. 실제 후보 리간드 크기가 더 크면 여유 크기를 재평가한다.

## 6. 재현성과 조회 기록

- 표적/종: P29597, ENSG00000105397, Homo sapiens 9606. 질병 범위: 판상 건선; Open Targets에서 psoriasis 및 psoriasis vulgaris를 구분해 조회.
- 구조 다운로드: `https://files.rcsb.org/download/8S9A.cif`, `.pdb`; 동일 형식으로 `6NZP`. 총 2 entries / 5개 단백질 사슬을 분석했다.
- UniProt: `https://rest.uniprot.org/uniprotkb/P29597.json` 단일 reviewed entry. 로컬 JSON과 구조 구성체 native sequence를 대조했다.
- Open Targets: 표적 페이지의 웹 색인에서 표적–질병 목록 확인. 상세 API 응답 및 전수 evidence pagination은 확보하지 못했으므로 정량 점수는 제시하지 않았다.
- 실제 다운로드 URL·시각·SHA-256: [sources/retrieval_log.json](sources/retrieval_log.json). 네트워크 실패 항목은 [sources/access_limitations.json](sources/access_limitations.json).
- 재현 스크립트: [fetch_target_sources.py](fetch_target_sources.py), [analyze_structures.py](analyze_structures.py), [prepare_receptor.py](prepare_receptor.py). 프로젝트 루트에서 `python experiment/analyze_structures.py`, `python experiment/prepare_receptor.py`로 로컬 원본을 사용해 재현 가능하다.
- 기존 `screen.py`와 `counts.csv`는 이번 작업에서 수정하지 않았다.
