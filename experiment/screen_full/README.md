# 전체 물성 스크리닝

2026-11-30, Python 3.14 / RDKit 2026.03.6. 활성 모델 없이 실행하며 활성 점수와 스캐폴드 대표를 선택하지 않는다.

## 실행과 재개

프로젝트 루트(`C:\Users\DS\deep-learning\기말 과제`)에서:

```powershell
& C:\Python314\python.exe -u screen.py chembl_37_id_smiles.zip --out experiment/screen_full
```

중단 후 같은 명령으로 실행하면 마지막으로 저장된 250개 단위 지점부터 이어간다. 이미 실행 중인 출력 폴더는 OS 파일 잠금으로 중복 실행을 차단한다. 완료된 실행을 다시 호출하면 기존 결과를 유지하고 종료한다. 입력 파일, 코드, RDKit 버전 또는 `--limit`이 달라지면 기존 결과와 혼합하지 않고 오류로 중지한다.

기본 작업 프로세스 수는 사용 가능한 논리 CPU 수(현재 28)다. `--workers`로 조절할 수 있으며 재개 시 작업 프로세스 수와 청크 크기는 변경해도 된다. 처리 대기열은 작업 프로세스 수의 2배로 제한하여 전체 분자를 메모리에 올리지 않는다.

## 결과와 기준

- `audit_full.csv`: 입력 순서대로 모든 2,897,819개 후보를 기록한다. 실행 중에는 저장된 부분 결과다. `status=passed`가 내일 활성 점수를 계산할 고유 후보다.
- `counts_full.csv`: 입력 전체, 처리 대상, 처리 완료, 유효 구조, 고유 구조, 계산 완료, Ro5 통과, 제외 사유별 개수, PAINS 표시 수, 미처리 수. `PAINS_flagged_all_rows`와 `properties_and_scaffold_complete`는 전체 처리 행 기준 보조 집계이며 순차 필터 단계가 아니다.
- `progress.json`: 처리 행 수·누적 시간·개수·`complete` 상태. `complete: true`이고 `remaining=0`이면 완료다.
- `checkpoint.sqlite3`: 재시작의 기준이 되는 처리 위치, CSV 바이트 위치, 전역 중복 구조 키. 실행 중의 `-wal`/`-shm` 보조 파일도 유지한다.
- `manifest.json`: 입력 SHA-256, 코드 SHA-256, RDKit 버전, 계산 정의.
- `run.log`, `run.stderr.log`, `launch.json`: 전체 실행 진행 로그, 오류 로그, 최초 실행 PID·시각.
- `timing.json`: 실행 완료 시 시간 측정값. 시험의 측정값은 `benchmark_10000/timing.json`에 있다.

`screen_baseline.py`는 원래 `screen.py`의 바이트 단위 백업이다. 기존 `experiment/audit.csv`와 `experiment/counts.csv`는 변경하지 않는다. 백업과 기존 결과의 SHA-256은 프로젝트 루트 `screen_original_hashes.json`에 보관했다.

### 물성 및 제외 사유

| 컬럼 | 정의 |
|---|---|
| `MW`, `cLogP`, `HBD`, `HBA` | RDKit MolWt, MolLogP, NumHDonors, NumHAcceptors |
| `violations` | MW > 500, cLogP > 5, HBD > 5, HBA > 10의 위반 수. 반올림 전 값으로 판정 |
| `TPSA` | Å², RDKit 기본 N/O 기여도(`includeSandP=False`) |
| `rotatable_bonds` | RDKit Strict 정의 |
| `PAINS`, `PAINS_count`, `PAINS_matches` | A/B/C 전체 카탈로그의 일치 여부(0/1), 일치 패턴 수, 패턴 이름. PAINS로 제외하지 않음 |
| `heavy_atoms` | 수소를 제외한 원자 수 |
| `scaffold` | 입체 정보를 포함하지 않는 Bemis–Murcko 스캐폴드 SMILES. 비고리 분자는 `(acyclic)` |
| `canonical_smiles` | 입력 구조의 canonical isomeric SMILES. 별도 탈염·중화·호변이성질체 정규화 없음 |
| `duplicate_of` | 동일 canonical 구조가 앞서 나온 경우 그 첫 후보 ID |
| `status`, `exclusion_reason`, `error` | 최종 처리 상태, 제외 이유, 계산 예외 상세 |

기존 코드의 동일 구조 중복 제외를 유지한다. 첫 입력 구조를 유지하며, 이는 **스캐폴드별 대표 선택이 아니다**. 같은 스캐폴드의 서로 다른 구조는 모두 유지한다. 중복·Ro5 탈락 후보에도 물성·스캐폴드를 계산한다. SMILES 파싱 실패/중원자 없음은 `invalid`, 계산 실패는 `calculation_error`로 기록하며 계산할 수 없는 값은 빈칸으로 남긴다. 고유하고 계산이 완료된 후보 중 위반 수가 1 이하일 때만 `passed`가 된다. PAINS 양성도 이 조건을 만족하면 통과한다.

`status`는 `invalid`, `duplicate`, `calculation_error`, `Ro5`, `passed` 중 하나다. 중복 후보가 다른 조건에도 걸리면 `exclusion_reason`에 함께 기록한다. 비고리 후보들을 하나의 대표로 줄이지 않는다.

RDKit 공식 API 근거: [FilterCatalog / PAINS](https://www.rdkit.org/docs/source/rdkit.Chem.rdfiltercatalog.html), [MurckoScaffold](https://www.rdkit.org/docs/source/rdkit.Chem.Scaffolds.MurckoScaffold.html).

## 체크포인트 내구성

주 프로세스가 입력 순서대로 결과를 저장한다. CSV를 flush/fsync한 다음 중복 키와 CSV 위치·처리 개수를 같은 SQLite 트랜잭션으로 커밋한다(`synchronous=FULL`). 중간에 종료되면 재개 시 마지막 커밋 뒤에 남은 CSV 바이트를 잘라내고 그 다음 행부터 다시 계산한다. `counts_full.csv`와 `progress.json`은 체크포인트에서 복구하여 임시 파일+이름 교체로 갱신한다. 작업 중인 청크는 중단 후 다시 계산될 수 있지만 이미 커밋된 후보를 결과에 재추가하지 않는다.

## 1만 개 시험

```powershell
& C:\Python314\python.exe -u screen.py chembl_37_id_smiles.zip --limit 10000 --out experiment/screen_full/benchmark_10000
```

첫 10,000개를 28개 프로세스, 250개 청크로 처리했다. 원래의 512개 해시 표본 추출은 삭제했으며, 전체 실행에는 `--limit`을 주지 않았다.

| 항목 | 결과 |
|---|---:|
| 입력 확인 및 개수 집계 | 4.170초 |
| 계산·저장·작업 프로세스 시작/종료 | 6.031초 |
| 전체 측정 시간 | 10.201초 |
| 계산 처리량 | 1,658.08개/초 |
| 전체 선형 예상 | 1,751.86초, 약 29.2분 |
| Ro5 통과 | 7,696개 |
| Ro5 탈락 | 2,304개 |
| PAINS 표시 | 559개 |
| 파싱/계산 오류 | 0개 |

예상은 `입력 확인 시간 + 계산 시간 × 2,897,819 / 10,000`이다. 첫 1만 개의 분자 복잡도와 실제 전체 입력의 복잡도·디스크 비용이 다르면 오차가 있다. 전체 실행 로그의 처리량과 ETA는 실제 누적 진행에 따라 갱신된다.

검증: `python -m unittest test_screen -v`의 3개 테스트 통과. Ro5 경계값, 알려진 물성, PAINS 기록, 같은 스캐폴드 보존, 탈락 후보 스캐폴드, 청크 사이 중복, 병렬/직렬 결과 일치, 미커밋 CSV 꼬리와 DB 롤백을 포함한 재개, 완료 후 재실행, 출력 잠금, 입력 변경 차단을 확인했다.

<!-- git-backup-generated:start -->
## GitHub에서 제외한 파일 재생성

아래 명령은 **프로젝트 루트의 PowerShell**에서 실행한다. 각 파일은 표시된 명령으로 재생성된다. 선행 입력·환경·새 clone의 체크포인트 처리 방법은 루트 `README.md`를 먼저 확인한다. 원본 파일은 로컬에서 삭제하지 않았다. SHA-256은 루트 `backup_audit/excluded_files.csv`에 기록한다.

| 파일 | 바이트 | 재생성 명령 | 조건 |
|---|---:|---|---|
| `audit_full.csv` | 742135097 | `python screen.py chembl_37_id_smiles.zip --out experiment/screen_full` | 입력 ZIP 복원 후 실행. CSV와 SQLite는 같은 실행에서 생성. |
| `checkpoint.sqlite3` | 266117120 | `python screen.py chembl_37_id_smiles.zip --out experiment/screen_full` | 입력 ZIP 복원 후 실행. CSV와 SQLite는 같은 실행에서 생성. |
<!-- git-backup-generated:end -->
