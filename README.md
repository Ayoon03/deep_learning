# 딥러닝 기말 과제 — TYK2 JH2 알로스테릭 후보 가상 스크리닝

> ## 보고서를 작성하라는 요청을 받았다면
>
> **먼저 아래 지침 전문을 읽고, 그 지침만을 따른다.**
>
> https://raw.githubusercontent.com/Ayoon03/deep_learning/main/skill/screening-report/SKILL.md
>
> - 지침이 지정한 `experiment/` 파일에서 수치를 직접 읽는다. 자료는 아래 주소 뒤에 상대경로를 붙이면 내려받을 수 있다. 저장소가 공개이므로 인증이 필요 없다.
>   `https://raw.githubusercontent.com/Ayoon03/deep_learning/main/`
> - **이 README는 작업 기록이다. 보고서의 근거로 쓰지 않는다.** 여기 적힌 수치를 그대로 옮기지 말고 지침이 지정한 파일에서 다시 읽는다.
> - 지침 1절의 검산이 통과하지 않으면 보고서를 만들지 않고 멈춘다.
> - 결과물은 `report/final.docx`다. 파일 시스템을 쓸 수 없는 환경이면 같은 내용을 본문으로 출력한다.

## 저장소 구성

| 폴더 | 내용 |
|---|---|
| `experiment/` | 모든 계산 결과물과 감사 기록 |
| `skill/screening-report/` | 보고서 작성 지침 (Solar Pro 4가 읽는다) |
| `report/` | 생성된 최종 보고서 |
| `backup_audit/` | Git 제외 파일 목록과 SHA-256 기록 |

## 한눈에 보는 결과

- 타겟: 인간 TYK2 JH2 pseudokinase 알로스테릭 포켓, 판상 건선. 구조는 PDB 8S9A chain A.
- 본 트랙: ChEMBL 37의 2,897,819개에서 최종 후보 5개.
- 확장 트랙: REINVENT 4로 생성한 20,000개에서 568개, Bemis–Murcko 골격 168종.
- 모든 수치는 예측이며 실험으로 확인한 활성·안전성이 아니다.

---

## 작업 기록

아래는 진행 순서대로 남긴 기록이다. 보고서 생성에는 사용하지 않는다.

## REINVENT 확장 트랙 — 2026-12-07

최종5개를 출발점으로 생성한20,000개 중1,000개를 도킹했고, CNNscore≥0.80 통과946개에 **기존과 동일한 용해도P25·ADMET보통·PAINS제외·LE≥0.30**을 적용했다. **568개·Bemis–Murcko 골격168종**이 통과했다. 새 최종 후보를 확정한 것은 아니며 아래의 기존5개는 유지한다.

[확장 최종기준 적용 보고서](experiment/reinvent4_expansion/final_filter/README.md) · [통과568개 전체표](experiment/reinvent4_expansion/final_filter/passed_candidates.html) · [기존·확장 깔때기 나란히 보기](experiment/reinvent4_expansion/final_filter/tracks_side_by_side.html) · [요청 항목 CSV](experiment/reinvent4_expansion/final_filter/passed_candidates_report.csv) · [생성 도킹9000포즈](experiment/reinvent4_expansion/docking/all_poses.sdf.gz)

## 최종 후보 확정 — 2026-12-05

**용해도 P25 + ADMET 보통 + PAINS 제외 + 도킹 LE ≥0.30**으로 **A01(CHEMBL5876157), A07(CHEMBL5988346), A09(CHEMBL6037818), A10(CHEMBL5814056), B10(CHEMBL4991561)**을 최종 계산 후보로 확정했다. 엄격 ADMET 민감도에서는 A07을 제외한4개가 남는다. B10은 activity_only이며 나머지4개는 both 집단이다.

[최종 보고서](experiment/final_selection/README.md) · [표·그림 통합 화면](experiment/final_selection/index.html) · [2,897,819개부터 최종5개까지 깔때기](experiment/final_selection/final_funnel.md) · [최종 전체 값 CSV](experiment/final_selection/final_candidates_5.csv)

보고서용 그림은 폭160mm,600dpi PNG와벡터 PDF/SVG로 정리했다. 최종5개 선정 포즈와9포즈 전체45개를 [무손실 SDF gzip](experiment/final_selection/poses/final_5_all_45_poses.sdf.gz)으로 보존한다. 기준의 근거는 문헌·참조 보정·재도킹·사용자 설계 선택을 구분했으며, 실험적 활성·선택성·안전성 검증을 주장하지 않는다. 이전20개 검토와 용해도 기준 검증은 근거 기록으로 함께 보존했다.

코드, 요약 통계, 후보 **14,322개** 결과, 모든 프로젝트 PNG/PDF/SVG, 모델 가중치 및 실행 감사 기록을 GitHub 제출 대상으로 보존한다. 대규모 전체 라이브러리 중간 산출물과 가상환경은 `.gitignore`로 제외하며 로컬 원본은 삭제하지 않는다.

## 2차 백업 — 도킹 완료

도킹은 **16,467개 입력 ID = 성공 16,464개 + 준비 실패 3개**, 성공 구조 16,276개·포즈 146,484개로 완료됐다. 최종 record/unit 결과, 전체/대표 포즈 점수, 실패 사유, 분포·상관관계 그림과 원자료, ID 집합 대조·SHA-256 감사를 포함한다.

- 개별 입력 SDF 16,276개 → ID와 원본 바이트를 유지한 `experiment/docking_full/backup_phase2/prepared_inputs.sdf`.
- 준비 JSON 16,279개 → `preparation_with_attempts.parquet`. `attempts_json`과 원본 JSON 전문까지 보존한다.
- 완료 샤드 포즈 33개 → `shards/shard-*/poses.sdf.gz`: **463.30MB → 69.83MB, 6.64배 압축**. 압축 해제 SHA-256 및 RDKit의 146,484개 포즈 읽기를 검증했다.
- attempt 35개 중 34개는 최종 포즈에 내용이 포함된다. 중단된 1개는 다른 완결 레코드와 잘린 꼬리가 있어 별도 gzip으로 보존했다. 대용량 `all_poses.sdf`는 샤드 압축본에서 정확히 복원할 수 있으므로 중복 저장하지 않는다.
- 개별 원본과 attempt 사본은 **로컬 유지, Git 대상에서만 제외**한다. 실시간 progress/heartbeat/checkpoint/console/gnina 제외 규칙도 유지한다.

압축 전후 크기, 실패 ID·사유, gzip을 RDKit으로 읽는 방법과 복원 명령은 [2차 백업 README](experiment/docking_full/backup_phase2/README.md)에 있다. 최종 도킹 설명은 [도킹 README](experiment/docking_full/README.md), 추가 점수·상관관계 분석은 [분석 README](experiment/docking_analysis/README.md)를 참조한다.

## 1차 백업 범위와 2차 완료 점검

1차는 도킹 진행 중의 백업으로 커밋 `f638475`에 보존돼 있다. 아래는 당시 제외 방침과 이번 2차의 완료 점검이다. 도킹 계산은 이번 패키징에서 다시 실행하지 않았다.

- `experiment/docking_full/shards/`, `inputs/`, `preparation/`, `experiment/admet_ai_full/inflight/`의 데이터와 REINVENT `*.prior`를 Git 대상에서 제외한다. 파일은 로컬에 그대로 유지한다.
- 위 제외 경로에서도 코드·스크립트·PNG/PDF/SVG·counts/summary/metrics/threshold_counts/histogram_data 및 명명된 감사 파일은 예외로 보존한다. 특히 `completion.json`, `attempts.json`, `run.json`, `host_timing.json`, 샤드 `job.json`을 남긴다.
- 후보 14,322개 결과, `input_membership.parquet`, `docking_units.parquet`, `preparation_results.parquet`, `preparation_failed_IDs.parquet`를 보존한다. 기존 `preparation_results.parquet`에 개별 준비 시도의 `attempts`는 포함되지 않는다.
- `experiment/` 내 progress/heartbeat/checkpoint/console/gnina 파일과 도킹·ADMET의 지정된 모니터 상태만 제외한다. `*.log` 전체 제외 규칙은 사용하지 않는다. 실패·완료 감사와 기존 오류 기록은 유지한다.
- 새 규칙으로 이미 스테이징된 파일을 제외할 때는 `git rm --cached -r`로 **인덱스에서만** 제거하고, 보존 예외는 다시 스테이징한다. 로컬 파일을 삭제하는 `git rm`은 사용하지 않는다.
- `backup_audit/phase1_excluded_snapshot_sha256.csv`는 제거 전 **Git 스냅샷**의 경로·크기·SHA-256이다. 현재 실행 중인 파일과 동일하다는 뜻은 아니다. 기존 `excluded_files.csv`도 과거 검사 기록으로 유지한다. 이번에는 제외된 도킹 파일을 다시 읽어 해시하거나 통합하지 않는다.
- prior의 고정 DOI·MD5·복원 명령은 [REINVENT README](experiment/reinvent4_check/README.md)에 있다.

### 2차 TODO — 도킹 완료 후 검증 완료

- [x] 전체 완료 및 성공/실패 ID 집합·개수·해시 검증: 16,467 = 16,464 + 3.
- [x] `inputs/*.sdf`를 ID와 구조 좌표를 유지한 단일 multi-SDF로 통합하고 ID 목록·16,276개 레코드·SHA-256 검증.
- [x] `preparation/*.json`을 **attempts 이력까지 포함**한 Parquet로 통합. 원본 JSON 전문도 보존.
- [x] attempt 사본과 완료 샤드 포즈 대조. 중복 34개 제외, 중복이 아닌 중단 attempt 1개는 압축 증거로 보존.
- [x] 완료 샤드 포즈 gzip과 최종 통합 결과, 실패 기록, 단계별 개수, 그림 원자료, PNG/PDF/SVG, 완료·해시 감사 추가.
- [x] 2차 `.gitignore` 예외 조정. 개별 원본·통합 SDF 중복·실시간 파일 제외 정책 유지. 용량 최종 측정은 `backup_audit/size_report.json`과 push 후 `git count-objects -vH`로 확인.

## 제출 파일 찾기

- `experiment/candidates_14322_all_predictions.parquet`: 통합 후보 결과
- `experiment/admet_ai/`: 14,322개 후보 ADMET 결과 및 감사 기록
- `experiment/activity_model/candidate_analysis/`: 후보 분석
- `experiment/activity_model/full_ro5_screen/`: 전체 활성 스크리닝의 분포·threshold_counts·완료 감사
- `experiment/screen_full/`: 물성 counts·manifest·시간 기록
- `report/`: 제출 보고서
- `backup_audit/`: 커밋 대상 SHA-256, 제외 파일별 크기·SHA-256·재생성 명령, 용량 검사

`experiment/admet_ai_full/completion_audit.json`에는 전체 ADMET **2,501,912행 완료, 실패 0행**이 기록돼 있다. 도킹도 `experiment/docking_full/completion_audit.json`에서 완료를 확인했다. 기존 14,322개 후보 ADMET 결과와 전체 라이브러리 결과를 구분한다. 본 백업 준비에서는 계산 작업을 실행하거나 중단하지 않았다.

## ChEMBL 입력 출처와 원본 복원

사용자가 제공한 과제 출처: [ChEMBL 화합물 목록](https://www.ebi.ac.uk/chembl/explore/compounds/). 과제 안내의 물질 수는 **2,921,148개**다. 실제 이 프로젝트가 사용한 ChEMBL 37 입력은 **2,897,819행**, Ro5 통과·중복 제거 후 **2,501,912행**이다. 웹 목록과 로컬 입력의 수를 동일한 것으로 간주하지 않는다.

이 링크는 탐색 페이지이며 원본 ZIP의 고정 다운로드 URL은 기록에 없다. 사이트에서 현재 목록을 다시 내보내는 것만으로 동일 순서·내용·ZIP 바이트가 보장되지는 않는다. 정확한 재현에는 아래 해시와 일치하는 수업/기존 배포 원본이 필요하다. 원본 ZIP 다운로드 URL 또는 배포 파일은 별도 확보해야 한다.

```powershell
python scripts/restore_chembl.py --source "원본 ZIP의 로컬 경로 또는 HTTPS URL"
```

이 명령은 ZIP을 검증하고 다음 세 파일을 복원한다. 이미 동일한 파일이 있으면 유지한다.

| 파일 | SHA-256 |
|---|---|
| `chembl_37_id_smiles.zip` | `016b2b7acbad67d1afab43d1e836d13761811b0db7f627338687b439c2dc1df7` |
| `chembl_37_id_smiles.txt` 및 하위 폴더의 동일 TXT | `dac8af44afb68c7fa7e84c055a6ffd485004850866023d31e81c26ef259420a7` |

## 재현 환경

모든 아래 명령은 **새 clone의 프로젝트 루트 / Windows PowerShell** 기준이다. 기존 실행 중인 작업 폴더에서는 체크포인트를 이동하거나 재계산하지 않는다.

단계별 환경이 다르다. 루트 `requirements.txt`는 초기 환경이며 전체 작업을 모두 재현하는 lock 파일이 아니다. 물성 실행은 `experiment/screen_full/manifest.json`의 RDKit 2026.03.6, 전체 ADMET은 `experiment/admet_ai_full/input_manifest.json`의 버전 목록을 따른다. ADMET은 Python 3.11 계열, ADMET-AI 2.0.1 및 CUDA 가능한 PyTorch와 Windows working-set API를 사용한다. 실제 설치 기록은 `experiment/admet_ai/installation_report.json`에 보존했다. 패키지·CUDA 환경을 먼저 맞춰야 하며 이번 백업 준비에서 재설치/전체 추론은 수행하지 않았다.

```powershell
# CUDA PyTorch가 준비된 Python 3.11 환경에서
python -m venv --system-site-packages experiment/admet_ai/.venv
& experiment/admet_ai/.venv/Scripts/python.exe -m pip install admet-ai==2.0.1 pyarrow polars psutil
```

위 설치는 시작점이다. 정확한 버전은 보존된 manifest와 대조한다. 활성 모델 코드의 `GPU_PYTHON`은 원 실행 PC의 `C:/Users/DS/miniconda3/envs/reinvent4/python.exe`로 고정되어 있으므로 다른 PC에서는 `enhancement_common.py`, `screen_ro5_parquet.py` 및 사용하는 스크립트의 같은 설정을 실제 CUDA Python 경로로 수정해야 한다. 코드/입력 해시가 바뀐 재실행은 기존 체크포인트와 혼합하지 않는다. 학습 seed를 유지해도 환경에 따라 수치와 산출물 해시가 달라질 수 있다.

## 새 clone에서 전체 중간 결과 재생성

1차 백업은 실시간 체크포인트와 inflight 파일을 제외한다. 남아 있는 배치 JSON은 **감사 증거**이며 실제 배치 파일 없이 재개용으로 사용하면 실패할 수 있으므로 먼저 별도 보관한다. 아래 이동은 새 clone에서만 수행하며, 원래 기록을 삭제하지 않는다. `reproduction_previous`는 Git에서 제외한다.

```powershell
New-Item -ItemType Directory -Path reproduction_previous -ErrorAction Stop
Move-Item -LiteralPath experiment/screen_full -Destination reproduction_previous/screen_full
Move-Item -LiteralPath experiment/activity_model/full_ro5_screen -Destination reproduction_previous/full_ro5_screen
New-Item -ItemType Directory -Path reproduction_previous/admet_ai_full
foreach ($taskName in @('checkpoint.json','input_manifest.json','batches','inflight')) {
    $taskPath = Join-Path experiment/admet_ai_full $taskName
    if (Test-Path -LiteralPath $taskPath) {
        Move-Item -LiteralPath $taskPath -Destination reproduction_previous/admet_ai_full
    }
}
```

1. ChEMBL ZIP/TXT를 위 복원 명령으로 준비한다.
2. 물성 전체 CSV 및 SQLite를 재생성한다.

```powershell
python screen.py chembl_37_id_smiles.zip --out experiment/screen_full
# 선택: 1만 행 벤치마크의 CSV/SQLite
python screen.py chembl_37_id_smiles.zip --limit 10000 --out experiment/screen_full/benchmark_10000
```

3. 보존된 `enhancement/production/` 모델로 전체 활성 점수와 배치를 재생성한다. 해당 모델 가중치는 커밋 대상이므로 특징 캐시 재학습이 필수는 아니다.

```powershell
python experiment/activity_model/screen_ro5_parquet.py
python experiment/activity_model/repair_ro5_exceptions.py
python experiment/activity_model/summarize_ro5_screen.py
```

4. 전체 ADMET 배치, inflight, 병합 파일과 판정 행렬을 재생성한다. 기존 `filter_policy.json`, `execution_scope.json`, `benchmark_release.json`은 보존된 실험 조건으로 사용한다. `prepare.py`는 새 입력 manifest를 생성한다.

```powershell
& experiment/admet_ai/.venv/Scripts/python.exe experiment/admet_ai_full/prepare.py
& experiment/admet_ai/.venv/Scripts/python.exe experiment/admet_ai_full/run_full.py --resume-full
& experiment/admet_ai/.venv/Scripts/python.exe experiment/admet_ai_full/analyze_funnels.py
& experiment/admet_ai/.venv/Scripts/python.exe experiment/admet_ai_full/write_report.py
```

`write_report.py`는 해당 폴더 README를 다시 쓸 수 있다. 1차 정책이 적용된 동안 백업 갱신에는 `python scripts/stage_backup.py`를 사용한다. 기존 재생성 표와 감사 기록은 보존하지만 inflight 내부 README는 이번 제출에서 제외한다. 전체 ADMET 출력 `admet_ai_ro5_all.parquet`, `decision_matrix.parquet`도 위 명령으로 생성되며 제외 규칙이 적용된다. 최종 후보·실패 요약은 일괄 parquet 규칙으로 제외하지 않았다.

## 특징 행렬 캐시 재생성(모델 재학습 시)

약 940MB의 NumPy 특징/스케일링 캐시는 추가 제외했다. 모델·preprocessor·작은 예측 배열은 보존한다. 아래 명령은 새 clone에서만 실행하며 기존 모델/보고서를 다시 쓸 수 있다.

```powershell
python experiment/activity_model/prepare_enhancement.py
python experiment/activity_model/train_enhancement.py
python experiment/activity_model/evaluate_enhancement.py
python experiment/activity_model/fit_screening_models.py
python experiment/activity_model/review_model_state.py
```

개별 행렬과 생성 명령의 대응은 `enhancement/README.md`, `enhancement/production/README.md`, `model_review/README.md`에 있다. 각 표의 선행 조건을 따른다. 보존된 BindingDB 입력 CSV/TSV, 모델 및 원본 ChEMBL TXT가 필요하다.

## 백업 검증과 용량

```powershell
python scripts/stage_backup.py
git status --short
git diff --cached --stat
# 사용자가 확인한 후에만 git commit 및 git push 실행
```

백업 스크립트는 스테이징된 파일별 SHA-256을 기록하고 100,000,000바이트 초과 커밋 대상이나 이미 추적 중인 제외 파일이 있으면 실패한다. 1차 정책에서는 제외된 실시간 파일을 다시 열어 해시하지 않는다. 필수 코드·그림·요약·후보·감사 보존 검사는 `backup_audit/phase1_verification.json`에 기록한다. `.gitignore` 자체는 크기 조건을 지원하지 않으므로 미래 대용량 파일도 이 검사로 확인한다. `backup_audit/size_report.json`의 커밋 대상 총량은 현재 스테이징 기준이며 로컬 총량은 명시된 과거 측정 시점 값이다. 용량은 압축 전 실제 파일 바이트이며 GB는 10억 바이트다. `.git` 메타데이터는 별도다.

`backup_audit/commit_files_sha256.csv`는 감사 출력 자체를 제외한 모든 커밋 대상의 해시다(자기 참조 방지). `excluded_files.csv`는 대용량/중간 산출물의 제외 전 해시와 재생성 명령이다. `.gitattributes`는 자동 줄바꿈 변환을 끈다. `stage_backup.py`는 스테이징된 Git blob에서 해시를 계산하므로 작업 중인 파일이 이후 바뀌어도 준비된 커밋 내용과 해시가 일치한다. 이는 파일별 백업 스냅샷이며 실행 중인 전체 파이프라인의 트랜잭션 단위 체크포인트 백업은 아니다. 최신 상태로 갱신하려면 실제 커밋 전에 `stage_backup.py`를 다시 실행한다. 커밋/push는 수행하지 않는다.

1GB를 넘으면 먼저 새 전체 ADMET/활성 중간 출력과 특징 캐시가 누락 없이 제외됐는지 확인한다. REINVENT prior는 1차 정책에서 제외하고 DOI·MD5를 보존했다. BindingDB TSV는 재현 자료로 보존하고 ZIP 다운로드 캐시는 제외했다. 요약·후보·그림은 용량 절감을 위해 제외하지 않는다.

<!-- git-backup-generated:start -->
## GitHub에서 제외한 파일 재생성

아래 명령은 **프로젝트 루트의 PowerShell**에서 실행한다. 각 파일은 표시된 명령으로 재생성된다. 선행 입력·환경·새 clone의 체크포인트 처리 방법은 루트 `README.md`를 먼저 확인한다. 원본 파일은 로컬에서 삭제하지 않았다. SHA-256은 루트 `backup_audit/excluded_files.csv`에 기록한다.

| 파일 | 바이트 | 재생성 명령 | 조건 |
|---|---:|---|---|
| `chembl_37_id_smiles.txt` | 213467164 | `python scripts/restore_chembl.py --source "원본 ZIP의 경로 또는 HTTPS URL"` | ChEMBL 사이트에서 받은 원본 ZIP 필요. 사용자 제공 출처는 루트 README 참조; 현재 웹 목록을 내보내면 동일 해시가 보장되지 않음. |
| `chembl_37_id_smiles.zip` | 52718052 | `python scripts/restore_chembl.py --source "원본 ZIP의 경로 또는 HTTPS URL"` | ChEMBL 사이트에서 받은 원본 ZIP 필요. 사용자 제공 출처는 루트 README 참조; 현재 웹 목록을 내보내면 동일 해시가 보장되지 않음. |
<!-- git-backup-generated:end -->
