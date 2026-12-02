# 재생성 안내

<!-- git-backup-generated:start -->
## GitHub에서 제외한 파일 재생성

아래 명령은 **프로젝트 루트의 PowerShell**에서 실행한다. 각 파일은 표시된 명령으로 재생성된다. 선행 입력·환경·새 clone의 체크포인트 처리 방법은 루트 `README.md`를 먼저 확인한다. 원본 파일은 로컬에서 삭제하지 않았다. SHA-256은 루트 `backup_audit/excluded_files.csv`에 기록한다.

| 파일 | 바이트 | 재생성 명령 | 조건 |
|---|---:|---|---|
| `jh2_mixed_classifier_scaled.npy` | 40842560 | `python experiment/activity_model/fit_screening_models.py` | prepare_enhancement.py로 특징 생성 후 실행; 모델을 재학습하므로 새 clone에서 수행. |
| `jh2_wt_classifier_scaled.npy` | 39604160 | `python experiment/activity_model/fit_screening_models.py` | prepare_enhancement.py로 특징 생성 후 실행; 모델을 재학습하므로 새 clone에서 수행. |
<!-- git-backup-generated:end -->
