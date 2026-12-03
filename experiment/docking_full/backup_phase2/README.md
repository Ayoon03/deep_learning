# 도킹 완료 — 2차 백업

입력 **16,467개 ID = 성공 16,464개 + 실패 3개**를 실제 테이블의 집합으로 다시 대조했다. 중복 구조를 합친 입력은 16,279개이며, 성공 구조 16,276개에서 **146,484개 포즈**가 반환됐다. 기존 원본 파일은 삭제하거나 덮어쓰지 않았다.

## 통합 파일

| 파일 | 내용 | 크기 |
|---|---|---:|
| `prepared_inputs.sdf` | 개별 3D SDF 16,276개의 원본 바이트를 연결한 단일 multi-SDF; title의 dock_id 유지 | 77,357,023 bytes |
| `prepared_inputs_index.parquet` | dock_id, 원본 경로, 레코드 번호, 바이트 위치/길이, 원본 SHA-256 | 1,126,308 bytes |
| `preparation_with_attempts.parquet` | 준비 JSON 16,279개, 기존 필드 + `attempts_json` + 원본 JSON 전문·SHA-256 | 3,966,466 bytes |
| `input_ID_reconciliation.parquet` | 16,467개 ChEMBL ID의 dock_id·성공/실패·사유 연결 | 298,432 bytes |
| `input_ID_reconciliation.json` | 입력/성공/실패 집합 일치 및 분리 검증, 원본 테이블 해시 | 감사 기록 |
| `failed_IDs_and_reasons.csv` | 실패 3개 ID와 원문 사유 | 474 bytes |

`attempts_json`은 시도별 필드가 달라도 손실 없이 보존하도록 JSON 문자열 컬럼으로 저장했다. `source_json_utf8`에는 각 원본 JSON의 전체 텍스트가 들어 있으며 UTF-8로 다시 인코딩하면 원본 SHA-256과 일치한다. 따라서 기존 `preparation_results.parquet`에서 빠진 attempts를 포함해 원본의 모든 필드를 복원할 수 있다.

```python
import json
import pandas as pd
prep = pd.read_parquet('experiment/docking_full/backup_phase2/preparation_with_attempts.parquet')
attempts = json.loads(prep.loc[0, 'attempts_json'])
```

## 포즈 압축과 읽기

완료된 33개 샤드의 `poses.sdf`를 각각 같은 폴더의 **`poses.sdf.gz`**로 저장했다. gzip level 6, mtime=0으로 생성했으며 원본 SDF는 로컬에 유지한다.

| 대상 | 압축 전 | 압축 후 | 배율 |
|---|---:|---:|---:|
| 완료 샤드 33개, 146,484개 포즈 | 463,303,783 bytes (463.30 MB) | 69,826,393 bytes (69.83 MB) | **6.64배**, 약 84.9% 감소 |
| 중복이 아닌 중단 attempt 증거 1개 | 10,264,576 bytes | 1,593,276 bytes | 별도 보존 |

`compression_audit.json`에 샤드별 크기, 압축 전/후 SHA-256, 압축 해제 바이트 일치 및 RDKit 레코드 수 검증을 기록했다. 33개 압축 파일의 **146,484개 레코드 전부**를 아래 방식으로 읽고 분자·ID를 대조했다. GNINA SDF의 2D 헤더/원자가 표기 때문에 도킹 좌표를 읽을 때는 `sanitize=False, removeHs=False`를 사용했다. 이는 좌표 로딩이며 추가 화학 정규화가 아니다.

프로젝트 루트에서:

```python
import gzip
from pathlib import Path
from rdkit import Chem

for path in sorted(Path('experiment/docking_full/shards').glob('shard-*/poses.sdf.gz')):
    with gzip.open(path, 'rb') as stream:
        for mol in Chem.ForwardSDMolSupplier(stream, sanitize=False, removeHs=False):
            if mol is None:
                raise ValueError(f'Unreadable pose: {path}')
            dock_id = mol.GetProp('_Name')
            coordinates = mol.GetConformer().GetPositions()
```

최종 `all_pose_metrics.parquet`의 `pose_file`은 원래 `.sdf` 경로이며 `sdf_record_index`는 샤드 내 0부터 시작하는 번호다. 원래 경로 뒤에 `.gz`를 붙여 압축본을 읽거나 아래 복원 스크립트로 원래 경로를 복원한다. 결과 테이블·원래 completion 해시는 변경하지 않았다.

## attempt 중복 대조

최종 포즈마다 `original_pose_file`과 `original_record_index`를 따라가 원본 기록을 대조했다. 비교 시 **CRLF/LF만 정규화**하고 ID, 좌표, 점수, 속성 텍스트와 중복 횟수를 그대로 비교했다. 146,484개 최종 포즈가 모두 원래 attempt 또는 재사용 벤치마크의 기록과 일치했다.

- attempt 포즈 파일 35개 중 **34개**의 모든 완결 레코드는 최종 샤드에 포함돼 있다. 이 사본들은 Git에서 제외하고 로컬에는 유지한다. 샤드에는 재사용 벤치마크도 섞이므로 파일 전체 해시가 동일하다는 의미는 아니다.
- `shard-0018/attempt-000/poses.sdf`에는 최종 결과와 다른 완결 레코드 1개와 잘린 꼬리 641바이트가 있다. 이를 동일한 중복으로 처리하지 않고 **원본 파일 전체**를 `attempt_exceptions/shard-0018__attempt-000.sdf.gz`에 보존했다.
- 샤드별 `completion.json`, `attempts.json`, `run.json`, `host_timing.json`, 입력 job 설정과 점수/결과 표를 보존했다.
- `all_poses.sdf`가 완료 샤드 SDF를 순서대로 연결한 결과와 바이트 단위로 같음을 SHA-256으로 확인했다. 중복된 대용량 통합 SDF는 Git에서 제외하고 샤드 gzip을 대표 보존본으로 삼았다.

세부 증거는 `attempt_comparison_audit.json`에 있다.

## 실패 3개

| ChEMBL ID | 단계 | 원인 |
|---|---|---|
| CHEMBL4471304 | preparation | 제한된 재시도 내 3D 생성 실패; 명시된 입체화학 유지 |
| CHEMBL6068559 | preparation | 동일 |
| CHEMBL1741786 | preparation | 동일 |

원문: `ValueError: 3D generation failed after bounded retries; specified stereochemistry unchanged`. 도킹 점수가 낮아서 탈락한 것이 아니라 입력 3D 준비에 실패한 것이다. `../failed_molecules.parquet`, `../preparation_failed_IDs.parquet`와 연결된다.

## 결과·그림

- `../record_results.parquet`, `../unit_results.parquet`: 원래 ChEMBL ID별 및 중복 제거 구조별 결과.
- `../all_pose_metrics.parquet`, `../top1_pose_metrics.parquet`, `../shards/shard-*/results.parquet`, `../shards/shard-*/pose_metrics.parquet`: 전체/대표 포즈 점수와 샤드 결과.
- `../figures/score_distributions.png` 및 PDF, `../histogram_data.tsv`, `../score_distribution_summary.tsv`, `../summary.json`: 분포·상관계수와 그림 원자료.
- `../../docking_analysis/`: 추가 점수 상관관계·분포·임계값 분석의 코드, 원자료, PNG/PDF 및 검증 기록.
- `../completion_audit.json`, `../summary_validation.json`, 이 폴더의 package/compression/attempt/ID 감사: 완료 및 해시 대조 근거.

## 새 clone에서 제외된 원본 형태 복원

기존 ADMET 환경(Python, pandas, pyarrow)에서 다음을 실행한다. 기존 파일은 해시만 확인하고 **덮어쓰지 않는다**. 원래 개별 입력·준비 JSON, 샤드 SDF, 통합 `all_poses.sdf`, 중복이 아닌 attempt 증거가 복원된다. 이 출력들은 계속 Git 제외 대상이다.

```powershell
& experiment/admet_ai/.venv/Scripts/python.exe scripts/restore_docking_backup.py
```

개별 원본에서 패키지를 다시 만들려면 동일 환경에 RDKit도 설치된 상태에서 `scripts/package_docking_backup.py`를 실행한다. 이번 작업에서는 예측·도킹을 새로 실행하지 않았다. `PAUSED.md`, pauses/repairs 및 중단 기록은 과거 실행 이력이며 최종 완료 여부는 `completion_audit.json`을 기준으로 한다.
