# Ro5 통과 전체 활성 점수 및 유사도

ChEMBL 37의 **2,501,912개** Ro5 통과·중복 제거 분자 전체를 계산했다. 원본 `experiment/screen_full/audit_full.csv`에서 `status == passed`인 행을 사용했다. 기존 규칙은 Ro5 위반 ≤1이며 PAINS를 추가 제외하지 않았다. source row 번호와 ChEMBL ID의 순서 해시를 대조해 원본 통과 행 전체가 정확히 한 번씩 포함됐음을 확인했다. 최종 점수 누락은 **0개**다.

## 결과 파일

- `ro5_activity_scores.parquet`: 전체 결과 단일 Parquet, **160.6 MiB**. 식별자·구조·원본 scaffold·모델 점수·유사도·상태만 저장하며 특징 벡터는 저장하지 않는다.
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

분자당 Morgan 지문(radius2,2048bits,chirality)을 **한 번** 만들었다. 해당 지문을 모델 특징과2053개 bulk Tanimoto 계산에 함께 사용하고, 처음447개 최대값과 전체2053개 최대값을 한 결과에서 계산했다. 주 처리+예외 보완의 후보 Morgan 생성 횟수는 정확히 **2,501,912회**다. 독립 정확도 확인용20개 재계산은 검증이며 운영 생성 횟수에 포함하지 않는다.

5만 개씩 공유 메모리에 이진 지문(uint8, 약97.7MiB)과 물성(float32, 약3.1MiB)만 올렸다. GPU 추론은 내부4096개씩 수행했다. 처리 후 특징은 누적 저장하지 않고 다음 배치에 재사용했다. CPU workers12, GPU는 RTX4060이다. 전체 관측 프로세스 트리 RSS 최대값은 **3.06 GiB**, CUDA 할당 최대값은 **54.6 MiB**다(RSS 합에는 공유 메모리 중복 계상이 포함될 수 있음).

첫50,000개는 **18.84초**, 전체 예상은 **15.7분**이라고 알린 뒤 나머지를 실행했다. 첫 배치를 재사용했다. 51개 배치 처리 시간 합계는 **13.0분**이며, 준비·사용자 안내·사후 검증/그림 시간은 별도다.

기본 중성화에서 원자가 오류가 난 **5개**는 삭제하지 않고, FragmentParent의 원래 전하를 유지해 점수를 계산했다. 최종 status는 `ok_charge_preserved`로 구분하며 원래 오류는 `repair_audit.json`과 원본 배치에 보존했다. 이 예외적 무기/이온성 구조에 대한 모델 적용성은 낮을 수 있다. 최종 단일 Parquet에는 보완한 점수가 반영돼 있다.

## 점수 기준 검토

| 혼합 분류 점수 기준 | 분자 수 | 비율 |
|---|---:|---:|
| ≥ 0.01 | 128,852 | 5.1501% |
| ≥ 0.1 | 14,466 | 0.5782% |
| ≥ 0.5 | 2,595 | 0.1037% |
| ≥ 0.9 | 1,313 | 0.0525% |
| ≥ 0.99 | 1,153 | 0.0461% |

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

<!-- git-backup-generated:start -->
## GitHub에서 제외한 파일 재생성

아래 명령은 **프로젝트 루트의 PowerShell**에서 실행한다. 각 파일은 표시된 명령으로 재생성된다. 선행 입력·환경·새 clone의 체크포인트 처리 방법은 루트 `README.md`를 먼저 확인한다. 원본 파일은 로컬에서 삭제하지 않았다. SHA-256은 루트 `backup_audit/excluded_files.csv`에 기록한다.

| 파일 | 바이트 | 재생성 명령 | 조건 |
|---|---:|---|---|
| `ro5_activity_scores.parquet` | 168396699 | `python experiment/activity_model/screen_ro5_parquet.py; python experiment/activity_model/repair_ro5_exceptions.py; python experiment/activity_model/summarize_ro5_screen.py` | 물성 audit_full.csv 및 보존된 production 모델 필요. 새 clone의 체크포인트 정리 방법은 루트 README 참조. |
<!-- git-backup-generated:end -->
