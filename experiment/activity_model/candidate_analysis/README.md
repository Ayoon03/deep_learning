# 주 후보 화학 필터·골격 다양성·유사도·회귀 분석

주 후보는 사용자가 확정한 **혼합 MLP ≥ 0.1인 14,466개**다. 혼합 점수를 주 점수로 유지한다. 두 분류기 모두 ≥ 0.1인 **13,940개**는 보고용 교차 확인 수치이며 독립 검증이나 추가 포함 조건이 아니다. 금속·무기 제외 후 동시 통과는 13,796개다.

## 금속·무기 제외

14,466개 중 **144개 제외**, **14,322개 유지**. 사유 조합별 건수: `{"metal_in_source_structure;carbon_free_parent": 78, "carbon_free_parent": 44, "metal_in_source_structure": 21, "simple_inorganic_carbon_parent": 1}`. 금속 원소별 포함 기록 수(중복 가능): `{"Li": 3, "K": 9, "Ra": 2, "Cs": 3, "Na": 34, "Ag": 6, "Al": 8, "Rb": 4, "Zn": 7, "Mg": 6, "Ca": 11, "Sr": 5, "Ba": 4}`.

원본 canonical_smiles의 모든 조각에서 preparation_audit.json에 열거한 금속 원소가 하나라도 검출되면 제외한다. 따라서 Na 등 금속 반대이온만 있는 염도 제외하며, 염을 떼어 구조를 구제하지 않는다. 탄소가 없는 모델 부모 구조, 열거한 단순 무기 탄소 구조도 제외한다. B/Si/Ge/As/Sb/Te는 자동 금속 제외 대상이 아니다. 이 명시적 규칙을 세 임계값에 동일하게 적용했다. 제외는 파생 후보 파일에만 적용하며 원본 전수 채점 파일은 보존한다.

## 임계값별 Bemis–Murcko 다양성

| 혼합 임계값 ≥ | 제외 전 분자 | 제외 | 남은 분자 | 제외 전 골격 | 남은 골격 | 무고리 분자 | 상위 20 골격 비중 |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.10 | 14,466 | 144 | 14,322 | 7,700 | 7,689 | 1 | 5.40% |
| 0.05 | 27,973 | 267 | 27,706 | 14,448 | 14,433 | 47 | 3.86% |
| 0.01 | 128,852 | 932 | 127,920 | 56,812 | 56,784 | 1,916 | 4.29% |

골격은 기존 모델 입력의 표준화된 부모 구조에서 RDKit Bemis–Murcko로 다시 계산했다. 동위원소·입체화학은 제거하고 원자 종류·결합 차수는 유지한다(탄소로 통일하는 generic scaffold가 아님). 고리가 없어 빈 골격인 분자는 별도 집계하고 골격 종류 수에서는 제외한다. 분자 수는 ChEMBL 후보 기록 수이며 정규화 후 중복되는 부모 구조 수는 threshold_diversity 파일에서 따로 확인할 수 있다. 골격 수만으로 화학적 거리나 활성 다양성을 보장하지는 않는다.

## 주 후보 상위 20개 골격

| ID | 분자 수 | 대표 ChEMBL | 골격 SMILES |
|---|---:|---|---|
| BM00001 | 57 | CHEMBL5843380 | `O=C(Nc1cc(-c2ccccc2)c2cc[nH]c2n1)C1CC1` |
| BM00002 | 51 | CHEMBL4537259 | `c1ccc(Nc2ccnc(Nc3ccccn3)c2)cc1` |
| BM00003 | 49 | CHEMBL5986429 | `O=C(Nc1cc(Nc2ccc(-c3cc[nH]n3)cc2)c2nc[nH]c2n1)C1CC1` |
| BM00004 | 45 | CHEMBL3685016 | `O=C(Nc1cc2ccc(-c3ccccc3)cc2cn1)C1CC1` |
| BM00005 | 44 | CHEMBL6047057 | `O=C(Nc1cc(Nc2ccccc2)c2nc[nH]c2n1)C1CC1` |
| BM00006 | 43 | CHEMBL4640445 | `c1ccc(Nc2ccnc(N3CCCCC3)n2)cc1` |
| BM00007 | 40 | CHEMBL5931577 | `O=c1[nH][nH]c2nc(Nc3ccccn3)cc(Nc3ccccc3)c12` |
| BM00008 | 40 | CHEMBL5410378 | `c1ccc(Nc2ccnc(Nc3ccc(N4CCOCC4)cc3)n2)cc1` |
| BM00009 | 38 | CHEMBL3689545 | `O=C(Nc1cc2ccc(-c3cccnc3)cc2cn1)C1CC1` |
| BM00010 | 37 | CHEMBL5997746 | `O=C(Nc1cc2cc(-c3cn[nH]c3)ccc2cn1)C1CCNCC1` |
| BM00011 | 37 | CHEMBL5948791 | `O=C1NCc2c(-c3cnc4ccccn34)ccc(Nc3ccc(N4CCCCC4)cn3)c21` |
| BM00012 | 37 | CHEMBL5771912 | `c1cc(Nc2ccc(N3CCNCC3)cc2)nc(Nc2ccc(N3CCNCC3)cc2)n1` |
| BM00013 | 35 | CHEMBL5558240 | `O=c1[nH]c2cnc(Nc3ccccc3)cc2n1C1CCCC1` |
| BM00014 | 35 | CHEMBL6064228 | `c1ccc(Nc2cc(Nc3ccccn3)nc3[nH]cnc23)cc1` |
| BM00015 | 33 | CHEMBL3885087 | `c1ccc(Nc2ccnc(Nc3ccccc3)n2)cc1` |
| BM00016 | 33 | CHEMBL5434662 | `c1ccc(Nc2ccncn2)cc1` |
| BM00017 | 31 | CHEMBL1911011 | `c1ccc2c(c1)ncn2-c1nc(N2CCOCC2)nc(N2CCOCC2)n1` |
| BM00018 | 30 | CHEMBL3949300 | `c1ccc(Nc2nc(Nc3ccc(N4CCOCC4)cc3)nc3c2CCN3)cc1` |
| BM00019 | 29 | CHEMBL5775637 | `c1ccc(Nc2cc(-c3ccccc3)ncn2)cc1` |
| BM00020 | 29 | CHEMBL4071150 | `c1cncc(-c2nc(N3CCOCC3)nc(N3CCOCC3)n2)c1` |

골격 ID는 이 주 후보 집합의 빈도순 ID이며 TSV/Parquet/그림에서 공통이다. 대표 ChEMBL ID는 각 골격에서 혼합 점수가 가장 높은 분자다. [구조 그림](top20_scaffold_structures.png), [벡터 구조 그림](top20_scaffold_structures.svg), [개수 그래프](top20_scaffold_counts.png), [전체 골격 집계](scaffold_counts.parquet).

## 점수와 유사도

| 대상 | 유사도 참조 | 점수 ≥ 0.5 · Tanimoto < 0.4 |
|---|---|---:|
| primary_before_exclusion | max_tanimoto_jh2_447 | 1,128 |
| primary_before_exclusion | max_tanimoto_jh2_unknown_2053 | 1,108 |
| primary_before_exclusion | max_tanimoto_two_benchmark_drugs | 2,131 |
| primary_after_exclusion | max_tanimoto_jh2_447 | 1,122 |
| primary_after_exclusion | max_tanimoto_jh2_unknown_2053 | 1,102 |
| primary_after_exclusion | max_tanimoto_two_benchmark_drugs | 2,125 |

주 유사도는 알려진 JH2 활성 447개에 대한 최대 Morgan Tanimoto다. 2,053개 참조(JH2+불명)와 두 약물(deucravacitinib/TAK-279) 기준도 별도 열과 패널에 표시했다. 447개는 모두 승인 약물이 아니므로 '기존 약'과 동일시하지 않는다. 원래 447/2,053개 유사도는 재계산하지 않고 검증된 기존 열을 그대로 사용했다. 두 약물 기준은 기존 모델과 동일한 Morgan 반지름 2·2048비트·입체화학 포함 조건이다. **주 점수 ≥ 0.5, 유사도 < 0.4**를 정확히 적용했으며 원소 제외 전후 건수도 모두 남겼다.

[2차원 분포 PNG](score_similarity_distribution.png), [PDF](score_similarity_distribution.pdf). 표본 추출 없이 남은 주 후보 전체를 2차원 빈도 격자로 표시한다. 로그 색상은 격자별 분자 수다. 저유사도·고점수 영역은 주황색 상자로 표시한다. 모델과 유사도는 같은 Morgan 정보를 사용하므로 독립적인 실험 근거는 아니다. 낮은 유사도는 모델의 외삽 위험도 함께 뜻한다.

## 회귀 점수 추가

14,466개에만 기존 **혼합 JH2·WT JH2·JH1 × 그래디언트 부스팅·MLP = 6개 회귀 모델**의 예측을 추가했다. 재학습은 하지 않았다. MLP는 `NVIDIA GeForce RTX 4060` GPU에서 추론했다. 모든 회귀 열은 `_pAffinity`로 끝나며 `9-log10(값_nM)` 단위다. 서로 다른 Ki/Kd/IC50/EC50를 합친 예측이므로 특정 IC50의 실측이나 직접적인 JH2/JH1 선택성 확정치로 해석하지 않는다. 사용 모델·학습 건수·SHA-256·전처리기는 regression_audit.json에 기록했다.

- `candidates_14466_with_regression.parquet`: 제외 사유를 포함한 원래 14,466개 전체 + 회귀 6열 + 약물 유사도
- `organic_candidates_with_regression.parquet`: 제외 후 후보 + 골격 ID + 위 점수
- `excluded_candidates.parquet`: 제외 목록과 사유
- `threshold_pool_audited.parquet`: 혼합 ≥ 0.01의 전체 후보와 화학 필터·골격 정보(이 확대 집합에는 회귀를 추가하지 않음)
- `high_score_low_similarity_*.parquet`: 참조 집합별 고점수·저유사도 후보
- `threshold_diversity.json/.parquet`, `scaffold_counts.parquet`, `top20_scaffolds.tsv/.parquet`: 집계

원래 250만 개 분류 점수와 모델 가중치는 그대로 유지했다. 기존 검증 예측과 겹치는 분자에서 회귀 6개 예측이 허용 오차 이내로 일치하는지 확인했다. 코드 재실행: `python experiment/activity_model/analyze_candidates.py`.

## 방법 및 소프트웨어 출처

- RDKit 2026.03.6, [공식 MurckoScaffold API](https://www.rdkit.org/docs/source/rdkit.Chem.Scaffolds.MurckoScaffold.html).
- RDKit 및 Matplotlib Scientific Agent Skills 절차를 사용했다. Kassis, T., Agarwal, V., He, Y., Patel, D., & Brueckner, A. M. (2026). Scientific Agent Skills: A Library of Procedural Knowledge for Research Agents. [arXiv:2609.00065](https://doi.org/10.48550/arXiv.2609.00065). 서지 정보는 2026-11-30 arXiv 기록(v2)에서 확인했다.
