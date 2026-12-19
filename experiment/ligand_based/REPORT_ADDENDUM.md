# 보고서 보완 부록: 리간드 기반 교차 확인

기존 결과 파일은 그대로 두고, 표에 반영할 추가 행·열을 여기에 정리했다. Chemprop 결과는 예측 순위 점수이며 실험 활성값이 아니다. 평가 배경은 실험적으로 비활성 확인된 물질이 아니라 미시험 ChEMBL 표본이다.

## 표 1에 추가할 방법 행

| 방법 | 출처 / 입력 → 출력 | 역할 |
|---|---|---|
| USRCAT | `experiment/ligand_based/usrcat/`; ZSB CCD 그래프·8S9A 포즈와 후보별 ETKDGv3/MMFF94 배좌 → 최대 USRCAT 유사도 | 형상·약리화학 특징 교차 확인 |
| O3A | `experiment/ligand_based/o3a/`; 후보 배좌와 ZSB → O3A 점수 및 대응 원자 RMSD | 기준 리간드에 대한 중첩 확인 |
| Gobbi Pharm2D | `experiment/ligand_based/pharm2d/`; 후보·평가 구조와 447개 JH2 활성 → 최대 Tanimoto | 2D 파마코포어 유사도 |
| Chemprop D-MPNN | `experiment/ligand_based/chemprop/`; 447 활성 + 4,500 미시험 배경, 보존 scaffold 분할 → 분류 순위 점수 | Morgan 지문·물성 입력을 쓰지 않는 그래프 신경망 비교축 |

## 표 2에 추가할 성능 행

| 모델 | AUC | EF 1% | EF 5% | 설명 |
|---|---:|---:|---:|---|
| Chemprop D-MPNN | 0.994191 | 63.530 | 19.122 | 그래프 신경망; 지문 미사용 |

EF 천장 대비 비율은 EF 1% **95.5%** (천장 66.5), EF 5% **95.6%** (천장 20.0)이다. 계산은 기존 정의대로 상위 `floor(N×비율)`개를 사용하고 경계 동점은 기대 적중 수로 처리했다. 평가 집합은 공통 4,521개(활성 68, 가정 음성 4,453)다. 학습 분할은 `experiment/activity_model/enhancement/jh2_mixed_classifier.csv`를 그대로 재사용했다. 새 분할은 만들지 않았다.

## 표 5에 추가할 열

| 후보 | Morgan 최대 Tc (기존, 447 활성) | USRCAT (ZSB 대비) | 최대 Tc (Gobbi 파마코포어) |
|---|---:|---:|---:|
| A01 (CHEMBL5876157) | 0.461 | 0.211 | 0.407 |
| A07 (CHEMBL5988346) | 0.461 | 0.274 | 0.484 |
| A09 (CHEMBL6037818) | 0.447 | 0.209 | 0.431 |
| A10 (CHEMBL5814056) | 0.475 | 0.223 | 0.429 |
| B10 (CHEMBL4991561) | 0.326 | 0.194 | 0.219 |

USRCAT은 CCD 결합 그래프와 8S9A 공결정 원자 좌표를 사용한 ZSB 기준 형상 유사도다. 파마코포어 열은 각 후보와 447개 활성 전체 사이의 최대 Gobbi Pharm2D Tanimoto다. 둘 다 계산 기반 비교값이며 결합이나 효능을 확정하지 않는다.

## 그림: Morgan과 Gobbi Pharm2D 유사도

평가 집합과 후보의 두 지문 유사도 순위 상관은 Spearman ρ = **0.380**였다. 축은 서로 다른 구조 표현을 사용하며, 이 정도의 상관은 두 축이 같은 신호라고 보기는 어렵지만 완전히 독립된 증거로 간주할 수도 없음을 뜻한다. 산점도 평가 집합 두 축은 누출 방지를 위해 같은 원래 학습 fold의 312 활성에 대한 최대 Tc를 사용했다. 최종 후보 5개도 동일 기준으로 별도 강조했다.

![Morgan과 Gobbi 파마코포어 최대 유사도 산점도](figures/morgan_vs_pharm2d.png)

자료: `experiment/ligand_based/pharm2d/evaluation_4521_similarity.csv`, `experiment/ligand_based/pharm2d/candidate_similarity_for_scatter.csv`

## 재현 및 감사 파일

수치 원본은 `chemprop/metrics.json`, `usrcat/usrcat_scores.csv`, `o3a/o3a_scores.csv`, `pharm2d/pharm2d_max_tc.csv`다. 입력 SHA-256, 소프트웨어 버전, 난수 시드, 배좌 최적화 상태, 구조 복원 경로는 `ligand_analysis_audit.json`, `conformer_optimization_audit.json` 및 단계별 `*_audit.json`에 저장했다. Chemprop은 CUDA RTX 4060에서 학습했으며 학습 시간은 **24.89초**다.
