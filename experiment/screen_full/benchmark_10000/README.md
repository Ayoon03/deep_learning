# 재생성 안내

<!-- git-backup-generated:start -->
## GitHub에서 제외한 파일 재생성

아래 명령은 **프로젝트 루트의 PowerShell**에서 실행한다. 각 파일은 표시된 명령으로 재생성된다. 선행 입력·환경·새 clone의 체크포인트 처리 방법은 루트 `README.md`를 먼저 확인한다. 원본 파일은 로컬에서 삭제하지 않았다. SHA-256은 루트 `backup_audit/excluded_files.csv`에 기록한다.

| 파일 | 바이트 | 재생성 명령 | 조건 |
|---|---:|---|---|
| `checkpoint.sqlite3` | 1171456 | `python screen.py chembl_37_id_smiles.zip --out experiment/screen_full/benchmark_10000 --limit 10000` | 입력 ZIP 복원 후 실행. CSV와 SQLite는 같은 실행에서 생성. |
<!-- git-backup-generated:end -->
