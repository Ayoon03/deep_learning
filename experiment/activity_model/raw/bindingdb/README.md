# 재생성 안내

<!-- git-backup-generated:start -->
## GitHub에서 제외한 파일 재생성

아래 명령은 **프로젝트 루트의 PowerShell**에서 실행한다. 각 파일은 표시된 명령으로 재생성된다. 선행 입력·환경·새 clone의 체크포인트 처리 방법은 루트 `README.md`를 먼저 확인한다. 원본 파일은 로컬에서 삭제하지 않았다. SHA-256은 루트 `backup_audit/excluded_files.csv`에 기록한다.

| 파일 | 바이트 | 재생성 명령 | 조건 |
|---|---:|---|---|
| `BindingDB_Assays_202611_tsv.zip` | 10148667 | `Invoke-WebRequest -Uri "https://www.bindingdb.org/rwd/bind/downloads/BindingDB_Assays_202611_tsv.zip" -OutFile "experiment/activity_model/raw/bindingdb/BindingDB_Assays_202611_tsv.zip"` | 다운로드 캐시. bindingdb_download_manifest.json의 SHA-256과 대조; 서버에서 같은 버전이 제공되어야 함. |
| `BindingDB_rsid_eaids_202611_tsv.zip` | 7565831 | `Invoke-WebRequest -Uri "https://www.bindingdb.org/rwd/bind/downloads/BindingDB_rsid_eaids_202611_tsv.zip" -OutFile "experiment/activity_model/raw/bindingdb/BindingDB_rsid_eaids_202611_tsv.zip"` | 다운로드 캐시. bindingdb_download_manifest.json의 SHA-256과 대조; 서버에서 같은 버전이 제공되어야 함. |
<!-- git-backup-generated:end -->
