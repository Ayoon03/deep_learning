# 재생성 안내

<!-- git-backup-generated:start -->
## GitHub에서 제외한 파일 재생성

아래 명령은 **프로젝트 루트의 PowerShell**에서 실행한다. 각 파일은 표시된 명령으로 재생성된다. 선행 입력·환경·새 clone의 체크포인트 처리 방법은 루트 `README.md`를 먼저 확인한다. 원본 파일은 로컬에서 삭제하지 않았다. SHA-256은 루트 `backup_audit/excluded_files.csv`에 기록한다.

| 파일 | 바이트 | 재생성 명령 | 조건 |
|---|---:|---|---|
| `background_features.npy` | 78432128 | `python experiment/activity_model/prepare_enhancement.py` | 원본 TXT 및 보존된 BindingDB 데이터/모델 필요. |
| `jh1_regression_external_scaled.npy` | 48636224 | `python experiment/activity_model/evaluate_enhancement.py` | prepare_enhancement.py로 특징 생성 후 실행; 보존된 모델/preprocessor 사용. |
| `jh1_regression_features.npy` | 2435648 | `python experiment/activity_model/prepare_enhancement.py` | 원본 TXT 및 보존된 BindingDB 데이터/모델 필요. |
| `jh1_regression_scaled.npy` | 2435648 | `python experiment/activity_model/train_enhancement.py` | prepare_enhancement.py 실행 후 재학습; 수치/해시는 실행 환경에 따라 달라질 수 있음. |
| `jh2_mixed_classifier_external_scaled.npy` | 48636224 | `python experiment/activity_model/evaluate_enhancement.py` | prepare_enhancement.py로 특징 생성 후 실행; 보존된 모델/preprocessor 사용. |
| `jh2_mixed_classifier_features.npy` | 40842560 | `python experiment/activity_model/prepare_enhancement.py` | 원본 TXT 및 보존된 BindingDB 데이터/모델 필요. |
| `jh2_mixed_classifier_scaled.npy` | 40842560 | `python experiment/activity_model/train_enhancement.py` | prepare_enhancement.py 실행 후 재학습; 수치/해시는 실행 환경에 따라 달라질 수 있음. |
| `jh2_mixed_regression_features.npy` | 3690560 | `python experiment/activity_model/prepare_enhancement.py` | 원본 TXT 및 보존된 BindingDB 데이터/모델 필요. |
| `jh2_wt_classifier_external_scaled.npy` | 48636224 | `python experiment/activity_model/evaluate_enhancement.py` | prepare_enhancement.py로 특징 생성 후 실행; 보존된 모델/preprocessor 사용. |
| `jh2_wt_classifier_features.npy` | 39604160 | `python experiment/activity_model/prepare_enhancement.py` | 원본 TXT 및 보존된 BindingDB 데이터/모델 필요. |
| `jh2_wt_classifier_scaled.npy` | 39604160 | `python experiment/activity_model/train_enhancement.py` | prepare_enhancement.py 실행 후 재학습; 수치/해시는 실행 환경에 따라 달라질 수 있음. |
| `jh2_wt_regression_external_scaled.npy` | 48636224 | `python experiment/activity_model/evaluate_enhancement.py` | prepare_enhancement.py로 특징 생성 후 실행; 보존된 모델/preprocessor 사용. |
| `jh2_wt_regression_features.npy` | 2452160 | `python experiment/activity_model/prepare_enhancement.py` | 원본 TXT 및 보존된 BindingDB 데이터/모델 필요. |
| `jh2_wt_regression_scaled.npy` | 2452160 | `python experiment/activity_model/train_enhancement.py` | prepare_enhancement.py 실행 후 재학습; 수치/해시는 실행 환경에 따라 달라질 수 있음. |
| `original_jh2_external_scaled.npy` | 48636224 | `python experiment/activity_model/evaluate_enhancement.py` | prepare_enhancement.py로 특징 생성 후 실행; 보존된 모델/preprocessor 사용. |
| `screening_evaluation_features.npy` | 48636224 | `python experiment/activity_model/evaluate_enhancement.py` | prepare_enhancement.py로 특징 생성 후 실행; 보존된 모델/preprocessor 사용. |
<!-- git-backup-generated:end -->
