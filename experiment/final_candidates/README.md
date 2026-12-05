# TYK2 JH2 최종 후보: 점수 우선 A / 신규성 우선 B

> 2026-12-05 확정: 이 폴더의 20개는 원래 검토 목록이다. 용해도 P25 + ADMET 보통 + PAINS 제외 + LE ≥0.30으로 **A01·A07·A09·A10·B10의 5개**를 사용자 지시에 따라 최종 확정했다. [확정 목록·전체 깔때기·보고서용 그림](../final_selection/README.md)을 최신 결론으로 사용한다. 이전 표·포즈는 근거로 보존하며 선정 포즈는 gzip으로도 제공한다.

사용자가 승인한 CNNscore ≥ 0.80 및 두 선별 규칙으로 각각 10개를 선정했다. 총 20개 고유 구조이며 목록 간 중복은 없다. 여기서 최종 후보란 이 계산 단계의 후속 검토 목록이며, 실험적 활성·선택성 또는 안전성이 검증된 분자라는 뜻은 아니다.

[표·구조·회전 가능한 3D 포켓 통합 보기](index.html) · [A 전체 값 CSV](A_score_priority_top10.csv) · [B 전체 값 CSV](B_novelty_priority_top10.csv) · [20개 합본 CSV](all_20_candidates.csv)

## 선별 규칙과 단위

- 분자별 저장된 9개 포즈에서 CNNscore ≥ 0.80인 포즈를 먼저 고르고, 그 안에서 affinity 최솟값의 포즈를 선택했다. 세 도킹 점수는 모두 그 동일 포즈의 값이다. 원래 CNNscore 순서의 포즈 번호도 CSV에 보존했다.
- A: 두 선별 방법 공통 `both` 집단 1,884개에서 affinity 오름차순 상위 10개.
- B: 집단에 관계없이 최대 Tanimoto < 0.4인 6,322개에서 affinity 오름차순 상위 10개. B를 A와 강제로 분리하지 않았으며, 독립적으로 선별한 결과 중복이 0개였다.
- affinity 동점이면 ChEMBL ID, dock_id 순서로 정했다. 구조 중복은 dock_id 단위로 한 번만 포함하고 모든 ChEMBL 별칭은 `all_chembl_ids`에 보존했다.
- 최대 Tanimoto의 참조는 기존 JH2 활성 447개이며 Morgan 반지름 2, 2048비트, includeChirality=True이다. 20개 모두 재계산하여 기존 저장값과 최대 차이 1.43e-8 이내임을 확인했다. 최근접 BindingDB monomer ID와 SMILES도 저장했다.
- 신규성은 이 447개 참조 집합에 대한 낮은 구조 유사도를 뜻한다. 모든 알려진 억제제, 문헌 또는 특허에 대한 신규성을 조사한 것은 아니다.
- affinity 단위는 kcal/mol(낮을수록 선호), CNNaffinity는 예측 pK(높을수록 선호), CNNscore는 포즈 품질 점수다. CNNscore는 선별 경계로만 사용했다.
- 용해도는 교수님 방식으로 학습한 기존 모델의 예측 log10(mol/L)이며 높을수록 더 잘 녹는 방향이다. 용해도·ADMET을 필터나 순위 결정에 사용하지 않았다.

## 후보 목록

### A — 점수 우선

| 후보 | ID | affinity | CNNscore | CNNaffinity | 집단 | 최대 Tanimoto | 예측 logS |
|---|---|---|---|---|---|---|---|
| A01 | CHEMBL5876157 | -11.5470 | 0.8114 | 7.6918 | both | 0.4605 | -4.0893 |
| A02 | CHEMBL3649653 | -11.5131 | 0.8200 | 7.5276 | both | 0.3671 | -4.7338 |
| A03 | CHEMBL3401264 | -11.2948 | 0.9458 | 8.0231 | both | 0.4024 | -5.9891 |
| A04 | CHEMBL3401280 | -11.2037 | 0.9305 | 8.0974 | both | 0.4091 | -6.1351 |
| A05 | CHEMBL5821256 | -11.1564 | 0.9540 | 8.0459 | both | 0.3659 | -5.6902 |
| A06 | CHEMBL4851740 | -11.1467 | 0.8607 | 7.5044 | both | 0.4051 | -5.0265 |
| A07 | CHEMBL5988346 | -11.0761 | 0.9266 | 8.0006 | both | 0.4605 | -5.3019 |
| A08 | CHEMBL3401276 | -10.9929 | 0.9287 | 8.2578 | both | 0.3889 | -6.4593 |
| A09 | CHEMBL6037818 | -10.9824 | 0.8773 | 7.5721 | both | 0.4471 | -3.4158 |
| A10 | CHEMBL5814056 | -10.9531 | 0.9458 | 7.9705 | both | 0.4750 | -4.7794 |

[10개 구조 그림 PNG](figures/A_structures_10.png) · [벡터 SVG](figures/A_structures_10.svg) · [선택된 10개 포즈 SDF](poses/A_selected_10_poses.sdf.gz)

### B — 신규성 우선

| 후보 | ID | affinity | CNNscore | CNNaffinity | 집단 | 최대 Tanimoto | 예측 logS |
|---|---|---|---|---|---|---|---|
| B01 | CHEMBL137369 | -13.9648 | 0.9343 | 7.1372 | activity_only | 0.1667 | -6.2749 |
| B02 | CHEMBL90041 | -13.0336 | 0.9211 | 5.8529 | activity_only | 0.1406 | -4.4810 |
| B03 | CHEMBL1214354 | -11.9779 | 0.8612 | 6.4838 | activity_only | 0.1494 | -5.2801 |
| B04 | CHEMBL6033204 | -11.9169 | 0.8525 | 7.6721 | activity_only | 0.2990 | -5.2600 |
| B05 | CHEMBL535877 | -11.7234 | 0.8941 | 7.4866 | similarity_only | 0.3662 | -5.5674 |
| B06 | CHEMBL243930 | -11.6626 | 0.9911 | 6.9805 | activity_only | 0.1449 | -3.4120 |
| B07 | CHEMBL1208417 | -11.6189 | 0.8650 | 6.5769 | activity_only | 0.2692 | -6.5423 |
| B08 | CHEMBL5639330 | -11.6039 | 0.9722 | 7.4530 | activity_only | 0.2581 | -3.4342 |
| B09 | CHEMBL5639581 | -11.5958 | 0.8537 | 7.1720 | activity_only | 0.2110 | -3.1254 |
| B10 | CHEMBL4991561 | -11.5522 | 0.8802 | 7.2559 | activity_only | 0.3258 | -3.5866 |

[10개 구조 그림 PNG](figures/B_structures_10.png) · [벡터 SVG](figures/B_structures_10.svg) · [선택된 10개 포즈 SDF](poses/B_selected_10_poses.sdf.gz)

## 주요 ADMET 백분위

기존 ADMET-AI 2.0.1 전체 Ro5 예측에서 가져온 승인 약물 2,579개 참조 백분위다. 높은 백분위는 해당 원점수가 크다는 뜻이다. 독성 항목은 낮을수록, 아래 흡수 항목은 높을수록 선호한다. 이는 실험적 위험률·흡수율이나 안전성 인증 기준이 아니다. 현재는 값만 붙였다.

아래 표에는 핵심 6항목을 표시했다. 전체 CSV/Parquet와 HTML에는 ClinTox, Pgp_Broccatelli, CYP3A4_Veith, CYP2D6_Veith, Solubility_AqSolDB를 포함한 11개 endpoint의 원점수와 백분위가 모두 있다.

### A 백분위

| 후보 | ID | hERG ↓ | DILI ↓ | AMES ↓ | Caco-2 ↑ | HIA ↑ | 경구 생체이용률 ↑ |
|---|---|---|---|---|---|---|---|
| A01 | CHEMBL5876157 | 75.8 | 80.6 | 62.1 | 21.2 | 46.3 | 70.8 |
| A02 | CHEMBL3649653 | 58.6 | 99.1 | 63.4 | 30.2 | 42.9 | 98.1 |
| A03 | CHEMBL3401264 | 71.0 | 99.5 | 34.4 | 37.4 | 54.4 | 92.6 |
| A04 | CHEMBL3401280 | 71.6 | 99.5 | 29.7 | 32.6 | 52.2 | 88.8 |
| A05 | CHEMBL5821256 | 91.3 | 89.8 | 84.9 | 27.3 | 49.6 | 57.2 |
| A06 | CHEMBL4851740 | 76.4 | 98.9 | 54.1 | 32.8 | 64.9 | 78.1 |
| A07 | CHEMBL5988346 | 86.4 | 97.4 | 64.0 | 26.3 | 49.6 | 76.2 |
| A08 | CHEMBL3401276 | 64.6 | 100.0 | 10.0 | 37.4 | 53.0 | 99.6 |
| A09 | CHEMBL6037818 | 65.3 | 86.6 | 57.2 | 20.2 | 42.9 | 82.6 |
| A10 | CHEMBL5814056 | 70.7 | 91.2 | 45.6 | 24.5 | 50.4 | 96.5 |

### B 백분위

| 후보 | ID | hERG ↓ | DILI ↓ | AMES ↓ | Caco-2 ↑ | HIA ↑ | 경구 생체이용률 ↑ |
|---|---|---|---|---|---|---|---|
| B01 | CHEMBL137369 | 58.2 | 99.7 | 88.8 | 42.2 | 65.5 | 11.3 |
| B02 | CHEMBL90041 | 41.6 | 99.5 | 90.8 | 26.9 | 58.8 | 9.0 |
| B03 | CHEMBL1214354 | 45.4 | 97.4 | 73.2 | 15.1 | 17.8 | 9.1 |
| B04 | CHEMBL6033204 | 86.9 | 98.7 | 90.3 | 43.1 | 72.5 | 95.9 |
| B05 | CHEMBL535877 | 60.9 | 99.0 | 38.9 | 35.1 | 52.8 | 94.9 |
| B06 | CHEMBL243930 | 50.1 | 99.5 | 90.2 | 65.4 | 42.8 | 18.9 |
| B07 | CHEMBL1208417 | 43.7 | 99.7 | 83.8 | 9.2 | 18.2 | 26.6 |
| B08 | CHEMBL5639330 | 69.9 | 98.6 | 71.8 | 23.2 | 37.4 | 66.5 |
| B09 | CHEMBL5639581 | 40.5 | 99.7 | 84.8 | 19.5 | 51.0 | 99.3 |
| B10 | CHEMBL4991561 | 51.2 | 92.1 | 93.7 | 24.9 | 54.7 | 91.4 |

판정 방향: hERG·DILI·AMES·ClinTox는 낮은 독성 점수/백분위 선호, Caco-2·HIA·Bioavailability·Solubility는 높은 값 선호. Pgp 및 CYP2D6/CYP3A4 항목은 **억제** 예측이며 여기서는 상호작용 위험 관점에서 낮은 값 선호로 표시했다. 기질 예측과 혼동하지 않는다. [전체 방향표](ADMET_endpoint_directions.csv)

## 포켓 접촉: 5 Å 이내 잔기

수용체는 실제 도킹에 사용한 `8S9A_A_receptor.pdb`(무수소, chain A)다. 선택된 도킹 포즈의 원래 좌표를 그대로 사용했다. 리간드와 단백질의 **중원자 쌍 중 하나라도 유클리드 거리 ≤ 5.0 Å**이면 해당 잔기를 포함했다. 잔기별 최소 거리와 가장 가까운 원자 쌍, 5 Å 이내 모든 원자 쌍을 저장했다. pocket PDB에는 접촉 잔기의 모든 중원자를 넣었으므로 일부 원자는 리간드에서 5 Å보다 멀 수 있다.

이는 거리 기반 접촉/근접 분석이다. 수소결합·염다리·π 상호작용 등의 종류를 각도, 전하, 양성자화까지 검증해 지정한 결과가 아니다. 그림의 주황 점선도 수소결합 표시가 아니다. 3D 그림은 보는 각도만 바꾸었으며 좌표는 움직이지 않았다.

총 472개의 후보–잔기 접촉과 6,805개의 중원자 쌍을 기록했다. 후보별 접촉 잔기는 17~28개이다.

| 후보 | ID | 접촉 잔기 수 | 가장 가까운 3개 (Å) |
|---|---|---|---|
| A01 | CHEMBL5876157 | 25 | A:THR599 2.76; A:GLU688 2.80; A:ARG775 2.81 |
| A02 | CHEMBL3649653 | 22 | A:GLU688 2.81; A:VAL690 2.81; A:THR599 3.08 |
| A03 | CHEMBL3401264 | 25 | A:VAL690 2.90; A:GLU688 2.93; A:ARG701 3.08 |
| A04 | CHEMBL3401280 | 25 | A:GLU688 2.82; A:VAL690 2.95; A:ARG701 3.22 |
| A05 | CHEMBL5821256 | 28 | A:VAL690 2.85; A:THR599 2.98; A:GLU691 3.00 |
| A06 | CHEMBL4851740 | 26 | A:ASN734 2.87; A:THR601 2.88; A:GLU688 2.92 |
| A07 | CHEMBL5988346 | 27 | A:GLU688 2.78; A:VAL690 2.80; A:LYS642 2.90 |
| A08 | CHEMBL3401276 | 25 | A:GLU688 2.73; A:VAL690 2.86; A:ARG701 2.97 |
| A09 | CHEMBL6037818 | 25 | A:ARG775 2.81; A:GLU688 2.83; A:THR599 2.89 |
| A10 | CHEMBL5814056 | 27 | A:GLU688 2.80; A:LYS642 2.83; A:LEU595 2.96 |
| B01 | CHEMBL137369 | 23 | A:GLN597 2.72; A:LYS642 2.94; A:VAL690 3.02 |
| B02 | CHEMBL90041 | 17 | A:LYS642 2.81; A:VAL690 2.89; A:LEU595 2.97 |
| B03 | CHEMBL1214354 | 19 | A:GLN597 2.61; A:LYS642 2.95; A:ASN739 2.99 |
| B04 | CHEMBL6033204 | 25 | A:LYS642 2.90; A:ASN739 2.93; A:ASN734 2.96 |
| B05 | CHEMBL535877 | 26 | A:GLU688 2.88; A:ARG701 3.01; A:VAL690 3.08 |
| B06 | CHEMBL243930 | 18 | A:VAL690 2.84; A:LYS642 2.88; A:GLU688 3.18 |
| B07 | CHEMBL1208417 | 19 | A:GLN597 2.64; A:VAL690 2.93; A:GLU691 3.06 |
| B08 | CHEMBL5639330 | 26 | A:VAL690 2.89; A:THR601 3.02; A:ASN739 3.15 |
| B09 | CHEMBL5639581 | 19 | A:LYS642 3.01; A:GLN597 3.09; A:LEU741 3.15 |
| B10 | CHEMBL4991561 | 25 | A:ARG775 2.71; A:ASN734 2.80; A:THR599 2.85 |

[20쪽 개별 포켓 그림 PDF](figures/all_20_pocket_contacts.pdf) · [전체 접촉 잔기 히트맵](figures/all_20_residue_contact_heatmap.png) · [잔기별 거리 CSV](residue_contacts_5A.csv) · [모든 원자 쌍 CSV](atom_pairs_5A.csv) · [잔기별 접촉 빈도](residue_contact_frequency.csv)

개별 구조 PNG/SVG는 `structures/`, 선택 포즈 SDF는 `poses/`, 5 Å 접촉 잔기 PDB와 개별 거리 CSV는 `pockets/`, 개별 포켓 PNG는 `figures/`에 있다. `index.html`에서 각 후보 자료로 연결된다.

## 검증과 재현

20개 모두 저장 SDF의 이름·세 점수가 원본 지표와 일치한다. 0.80 통과 포즈 중 최소 affinity 선택, A/B 선별 규칙, 구조 고유성, 447개 참조 유사도, 필수 주석 무누락을 확인했다. SDF와 2D SMILES의 원자 연결성이 일치하며, 별도의 KD-tree 거리 계산으로 20개의 접촉 잔기 집합을 모두 재검증했다. 원본 파일 SHA-256은 변경되지 않았다. 추가 도킹, 모델 학습 또는 ADMET/용해도 추론은 하지 않았다.

3D 뷰어는 3Dmol.js 3.0.0의 로컬 사본을 사용한다. 분자 자료는 HTML에 포함되며 외부 서버에 보내지 않는다. 별도의 headless Edge에서 20개 후보 전환·잔기 표·리간드 원자 표시를 검증했고 JavaScript 예외는 0개였다. 브라우저에서 WebGL이 지원되지 않으면 PNG/PDF를 사용할 수 있다.

소프트웨어: Python 3.11.18, RDKit 2026.09.2, pandas 3.1.0. GNINA는 기존 실행 v1.3.3의 저장 결과다. 전체 생성 코드는 select_candidates.py, make_visuals.py, finalize_report.py이며 검증 기록은 selection_audit.json 및 validation.json에 있다.

## 출처

- 기존 프로젝트 ChEMBL 37/BindingDB JH2 447개, 저장 GNINA 포즈, 교수님 용해도 예측, ADMET-AI 전체 예측을 재사용했다. 원본 경로와 해시는 selection_audit.json에 있다.
- RDKit: https://www.rdkit.org/ . 2D 그림은 원래 model_smiles의 결합과 입체화학을 사용했다.
- 3Dmol.js: https://github.com/3dmol/3Dmol.js . 브라우저 번들·라이선스·다운로드 URL/버전/해시는 assets/에 보관했다. 공식 빌드 URL의 HTTP 403 이후 jsDelivr의 npm 배포본을 받아 로컬에 고정했다.
- McNutt et al. (2021), GNINA 1.0. https://doi.org/10.1186/s13321-021-00522-2 .
- Kassis, T., Agarwal, V., He, Y., Patel, D., & Brueckner, A. M. (2026). Scientific Agent Skills: A Library of Procedural Knowledge for Research Agents. https://doi.org/10.48550/arXiv.2609.00065 . RDKit 작업 지침을 참고했으며 현재 arXiv 메타데이터를 확인했다.
