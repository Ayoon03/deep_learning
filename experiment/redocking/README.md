# TYK2 8S9A / ZSB 재도킹 검증

수소 없는 입력 수용체의 CNN 1순위 포즈만 성공했다. 두 수소 추가 입력은 1순위 RMSD가 3 Å를 초과하여, 사용자가 지정한 중단 기준에 따라 **100개 속도 비교와 전체 후보 도킹은 시작하지 않았다.** 아래 3개 수용체 비교 외의 도킹은 0건이다.

## 실행 환경과 조건

Docker Desktop은 실행 중이었다(4.90.0, Engine 29.7.2, Linux 컨테이너). `gnina/gnina:latest` 태그는 없었지만 로컬 `gnina/gnina:v1.3.3` 이미지를 확인하고 사용했다. GNINA 실행 버전은 `v1.3.3 master:6fe1ce2 Built Jun 30 2026`, GPU는 RTX 4060 8 GB, 컨테이너 CUDA는 12.6이다. 이미지 digest와 명령은 [run_configuration.json](run_configuration.json) 및 각 `*_run.json`에 저장했다.

- seed: 20261130, num_modes: 9, exhaustiveness: 8, CPU: 8, GPU 사용.
- empirical scoring: Vina, CNN: `--cnn_scoring rescore`, 포즈 정렬: `--pose_sort_order CNNscore`.
- [원본 docking_box.json](../receptor/docking_box.json): 중심 (9.3595, −36.2905, 26.556) Å, 크기 22 × 22 × 22 Å. 값 변경 없음.
- 시간은 Docker 시작/종료와 결과 파일 출력을 포함한 각 ZSB 단일 실행의 벽시계 시간이다. 100개 후보의 분자당 평균 시간이 아니다.

## 새 출발 좌표와 RMSD 정의

[RCSB ZSB](https://www.rcsb.org/ligand/ZSB)의 분자와 대응되는 프로젝트 내 검증 SMILES에서 RDKit 2026.03.6로 새 좌표를 만들었다.

```text
CNc1cc(Nc2cccn(-c3ccccn3)c2=O)nc2c(C(=O)N[C@@H]3CC[C@H]3OC)cnn12
```

SMILES → 수소 추가 → 무제약 ETKDGv3 20개 conformer → MMFF94s 최적화 → 수렴한 최저 에너지 conformer를 선택했다. 결정 좌표는 새 입력 SDF를 저장한 뒤에만 평가용으로 읽었다. 결정 좌표를 복사하거나 제약·중첩 정렬에 쓰지 않았다. 입력은 원점 부근이며 결정 좌표계에서 초기 RMSD는 46.42 Å이다. [새 입력 SDF](ZSB_fresh_3d.sdf), [준비 감사 기록](ligand_preparation_audit.json).

RMSD는 수소를 제외한 34개 원자에 대해 **단백질 좌표계를 유지**하며 `rdMolAlign.CalcRMS`로 계산했다. 분자 그래프 대칭과 공명 말단기 대칭을 고려하고 `maxMatches=1000000`, `symmetrizeConjugatedTerminalGroups=True`를 사용했다. 도킹 결과에 rigid alignment를 하지 않았다. 원자 순서 역전 시 0 Å, 전체를 10 Å 평행이동하면 10 Å가 나오는 점검을 통과했다. 초기 리간드의 shape-aligned RMSD는 준비 감사의 별도 진단값이며 성공 판정에 사용하지 않았다.

## 1순위 결과

| 입력 수용체 | 대칭 RMSD (Å) | affinity (kcal/mol) | CNNscore | 시간 (초) | 판정 |
|---|---:|---:|---:|---:|---|
| `8S9A_A_receptor.pdb` | 0.771 | -9.581 | 0.8034 | 8.43 | 성공 |
| `8S9A_A_receptor_h.pdb` | 7.451 | -8.647 | 0.8409 | 7.66 | 실패 |
| `8S9A_A_receptor_h_std.pdb` | 7.451 | -8.647 | 0.8409 | 7.47 | 실패 |

판정은 RMSD <2 Å 성공, 2–3 Å 애매, >3 Å 실패이다. affinity는 낮을수록, CNNscore는 높을수록 유리한 모델 점수다. CNNscore를 실제 결합 확률이나 활성값으로 해석하지 않는다. 기계 판독 결과는 [redocking_results.tsv](redocking_results.tsv), 전체 27개 포즈는 [all_pose_metrics.tsv](all_pose_metrics.tsv)에 있다.

![결정 포즈와 각 수용체의 1순위 포즈](top1_pose_overlay.png)

## 실패 진단과 수용체 선택

수소 추가 수용체 둘 모두 **CNN 2순위에 RMSD 0.722 Å의 결정 구조 유사 포즈**가 있다. 이 포즈의 affinity는 −9.595 kcal/mol, CNNscore는 0.8099이다. 생성된 9개 중 empirical affinity 및 CNNaffinity로는 이 포즈가 가장 좋지만, CNNscore가 다른 포즈(1순위, RMSD 7.451 Å)를 우선했다. 기존 결과만 분석했으며 재도킹·재점수 계산은 하지 않았다. 2순위 성적을 원래 1순위 검증의 성공으로 바꾸지 않았다.

AMBER 명명과 표준 HIS 명명의 9개 포즈는 좌표 및 점수가 모두 동일하다(최대 좌표 차이 0). 따라서 이번 비교는 HIS 명명이 실패의 원인이라는 근거가 되지 않는다. 수소 추가 전후 좌표가 달라진 중원자 12개는 모두 결정 리간드에서 5 Å 밖에 있다. 정확한 양성자화·원자 타입 기여는 이 비교로 분리할 수 없다.

상자는 결정 포즈에 대해 각 축 5.24, 5.46, 7.94 Å 여유가 있으며, 올바른 포즈가 실제 생성되었다. **이번 고정 seed·정렬 조건에서 성공 판정을 받은 입력은 `8S9A_A_receptor.pdb` 하나다.** 다만 수소 없는 입력 로그에 Open Babel 방향족 결합 인식 경고(`Failed to kekulize aromatic bonds`)가 있으므로, RMSD 통과만으로 모든 원자 타입이나 양성자화가 적절하다고 결론낼 수 없다. 입력에 수소가 없다는 의미이지 GNINA 내부 처리 후에도 수소가 전혀 없다는 주장은 아니다.

입력 리간드가 상자 밖이라는 로그는 원점 부근의 새 출발 좌표에 대한 것이다. **최종 27개 포즈의 중원자 중심은 모두 상자 안**임을 별도로 확인했다([pose_box_containment.tsv](pose_box_containment.tsv)).

![수소 추가 수용체의 1순위와 2순위](hydrogenated_rank1_vs_rank2.png)

진단 원자료: [failure_diagnosis.json](failure_diagnosis.json), [기존 포즈 정렬 비교](existing_pose_ranking_diagnostics.tsv), [중원자 좌표 차이](receptor_heavy_atom_changes.tsv).

## 100개 후보 속도 비교

| 모드 | 실행 후보 수 | 분자당 평균 시간 |
|---|---:|---|
| CNN 없음 (`none`) | 0 | 미측정 |
| CNN 사용 (`rescore`) | 0 | 미측정 |

두 수용체의 1순위 RMSD >3 Å로 중단 기준이 발동했다. ZSB 한 분자 실행 시간을 후보 100개의 평균이나 전체 14,322개 예상 시간으로 대체하지 않았다. [benchmark_status.json](benchmark_status.json)에 미실행 이유와 null 시간을 기록했다. 전체 도킹도 시작하지 않았다.

## 후보 14,322개의 크기

입력은 [candidates_14322_all_predictions.parquet](../candidates_14322_all_predictions.parquet)의 기존 14,322행이다. 14,169개 고유 model_smiles의 기하를 계산해 중복행에 복원했다. 후보를 추가로 제거하거나 점수를 바꾸지 않았다.

각 분자의 최대 길이는 **최대 3개 새 conformer에서 얻은 중원자 중심 사이 최대 거리의 최댓값**이다. 가능한 모든 conformation에 대한 전역 최대 길이가 아니다. ETKDGv3, MMFF94s 또는 UFF를 사용했고, 초기 실패 6개에는 제한 시간 내 대체 embedding을 시도해 3개를 복구했다. 초기 MMFF conformer가 하나도 수렴하지 않은 구조에는 최대 10,000회 최적화를 별도로 적용했다. 원래 결과와 배치 체크포인트는 보존했다.

상자 적합성은 각 conformer를 회전시켜 **중원자 van der Waals 반경을 포함한 x·y·z 폭 모두가 22 Å 이하인지** 확인했다. 64개 고정 무작위 회전, 단위회전, PCA 배치 및 경계 사례 Powell 최적화를 사용했다. 길이가 22 Å를 넘더라도 입방체의 대각선(38.11 Å) 방향으로 들어갈 수 있으므로 길이 하나로 배제하지 않았다. 수소 vdW 외곽과 실제 포켓 충돌은 이 크기 분석에 포함하지 않았다.

| 분위수 | 중원자 수 | 최대 길이 추정값 (Å) | 찾은 배치의 입방체 한 변 (Å) |
|---|---:|---:|---:|
| 0% | 1 | 0.00 | 3.40 |
| 25% | 25 | 12.89 | 11.71 |
| 50% | 30 | 14.89 | 12.87 |
| 75% | 33 | 16.91 | 13.98 |
| 90% | 36 | 18.72 | 14.91 |
| 95% | 38 | 19.94 | 15.55 |
| 99% | 43 | 22.49 | 17.02 |
| 100% | 86 | 29.51 | 20.90 |

- 3D 평가 가능: **14,319개**. 적어도 한 표본 conformer가 22 Å 상자에 들어가는 배치를 찾음: **14,319개**.
- 표본 conformer 어느 것도 들어가지 않은 분자: **0개**. 모든 생성 conformer에서 들어가는 배치를 찾은 분자: 14,317개.
- 최대 길이 추정값 >22 Å: **194개**. 이는 상자 부적합 개수가 아니다.
- 3D 생성 미확인 **3개**: CHEMBL4471304, CHEMBL6068559, CHEMBL1741786. 지정 입체화학을 지우거나 임의로 바꾸지 않았다. 상자에 들어간 것으로 세지 않았다.
- 기하 품질: all_conformers_converged: 13,865; some_conformers_unconverged: 449; force_field_unavailable: 5; not_generated: 3. 미수렴 conformer가 남아 있거나 force-field 파라미터가 없는 행의 기하는 잠정 추정값이다. 전자는 일부 conformer의 최적화가 미수렴한 경우이며, 후자 5개는 Se 함유 구조이다.

중원자가 가장 많은 후보 `CHEMBL410784`는 86개이며, 찾은 vdW 배치 크기는 **16.32 × 16.25 × 14.69 Å**로 들어간다. 최대 길이 추정값이 가장 큰 후보 `CHEMBL5278651`는 **29.51 Å**, 가장 큰 입방체 변이 필요한 후보 `CHEMBL4292272`의 찾은 배치는 **19.78 × 20.90 × 19.21 Å**이다. 이 경우 가장 좁은 양쪽 합계 여유는 1.10 Å에 불과하다. 들어가는 배치의 존재만 확인했으며, 자유로운 자세 탐색 여유나 포켓 수용 가능성을 보장하지 않는다.

![후보 크기 분포](candidate_size_distributions.png)

최종 파일은 `_final` 접미사를 사용한다. 초기 파일은 추적을 위해 남겨두었다.

- [최종 14,322행 크기 parquet](candidate_sizes/candidate_size_distribution_final.parquet)
- [최종 요약 JSON](candidate_sizes/summary_final.json), [분포 분위수](candidate_sizes/distribution_quantiles.tsv)
- [길이 >22 Å 후보](candidate_sizes/length_over_22A_final.tsv), [3D 실패 후보](candidate_sizes/geometry_failures_final.tsv), [기하 품질 주의 행](candidate_sizes/provisional_geometry_final.tsv)
- [길이가 긴 상위 20개](candidate_sizes/longest_20_final.tsv), [중원자가 많은 상위 20개](candidate_sizes/largest_heavy_atoms_20_final.tsv)
- 그림의 PDF: [1순위 겹침](top1_pose_overlay.pdf), [1·2순위 비교](hydrogenated_rank1_vs_rank2.pdf), [크기 분포](candidate_size_distributions.pdf)

## 재현과 감사

`redock_zsb.py`는 3개 수용체 비교를, `diagnose_and_plot.py`는 기존 포즈 진단을 수행한다. `analyze_candidate_sizes.py`는 500개 배치 체크포인트로 크기를 계산하며, `repair_size_failures.py`와 `refine_size_convergence.py`는 제한된 크기 계산 재시도만 한다. `finalize_report.py`는 저장된 결과를 합치고 보고서를 생성한다. 재현 스크립트 어느 것도 전체 후보 도킹을 실행하지 않는다.

[completion_audit.json](completion_audit.json)에 원본 수용체 3개·결정 리간드·상자 SHA-256 불변, 후보 원본 불변, 행 수/순서 일치, 실행 범위를 기록했다. 독립 seed 반복이나 전향적 후보 성능까지 검증한 결과는 아니다.

방법 출처: [GNINA 공식 저장소](https://github.com/gnina/gnina), [RDKit CalcRMS 공식 문서](https://www.rdkit.org/docs/source/rdkit.Chem.rdMolAlign.html), [RDKit ETKDG 공식 문서](https://www.rdkit.org/docs/source/rdkit.Chem.rdDistGeom.html), [RCSB ZSB](https://www.rcsb.org/ligand/ZSB).

작업 절차에 사용한 RDKit·Matplotlib·자원 점검 스킬의 출처: Kassis, T.; Agarwal, V.; He, Y.; Patel, D.; Brueckner, A. M. (2026). *Scientific Agent Skills: A Library of Procedural Knowledge for Research Agents*. [arXiv:2609.00065](https://doi.org/10.48550/arXiv.2609.00065). 분자별 계산 결과의 근거는 이 보고서에 연결한 실행 로그와 데이터다.
