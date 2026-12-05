# 최종 깔때기

| 단계 | 남은 수 | 집계 단위 | 임계값 / 규칙 | 근거 및 한계 | 원자료 |
| --- | --- | --- | --- | --- | --- |
| ChEMBL 37 입력 | 2,897,819 | ChEMBL ID | 전체 chemreps; 헤더 제외 | ChEMBL 37 배포 자료 2,897,819행 확인 | [experiment/screen_full/counts_full.csv](../../experiment/screen_full/counts_full.csv) |
| 유효 구조 | 2,897,804 | ChEMBL ID | RDKit 파싱 성공 및 중원자 존재 | 계산 가능한 구조만 유지; 파싱 실패 15개 보존 | [experiment/screen_full/counts_full.csv](../../experiment/screen_full/counts_full.csv) |
| 원본 canonical 구조 중복 제거 | 2,897,639 | 고유 원본 구조 / 대표 ID | canonical isomeric SMILES 완전 일치 시 첫 행 | 입체화학을 보존한 정확 중복 제거; 165개 별칭 중복 | [experiment/screen_full/README.md](../../experiment/screen_full/README.md) |
| Ro5 통과 | 2,501,912 | 대표 ChEMBL ID | MW >500, cLogP >5, HBD >5, HBA >10 중 위반 ≤1 | Lipinski 경험칙의 네 경계; 위반 1개 허용은 기존 프로젝트 정책. 경구 효능 보장은 아님 | [experiment/screen_full/README.md](../../experiment/screen_full/README.md) |
| 활성·유사도·ADMET 전체 예측 | 2,501,912 | 대표 ChEMBL ID | 예측만 저장; 이 단계 ADMET 필터 없음 | 전체 분포·순서 비교를 위해 모두 계산; WT는 교차 확인용 | [experiment/admet_ai_full/completion_audit.json](../../experiment/admet_ai_full/completion_audit.json) |
| 주 후보: 혼합 MLP | 14,466 | ChEMBL ID | jh2_mixed_classifier_score ≥ 0.10 | 사용자가 확정한 탐색 폭. ≥0.10/0.05/0.01 골격 다양성 비교를 기록; 보정된 활성 확률이나 검증된 생물학적 경계 아님 | [experiment/activity_model/candidate_analysis/README.md](../../experiment/activity_model/candidate_analysis/README.md) |
| 주 후보: 금속·무기 제외 | 14,322 | ChEMBL ID | 원본에 금속 없음; 부모 구조 탄소 있음; 열거된 단순 무기 탄소 제외 | 사용자 요청 유기 후보 정의. 금속 반대이온도 제외; 규칙 목록과 144개 사유 보존 | [experiment/activity_model/candidate_analysis/preparation_audit.json](../../experiment/activity_model/candidate_analysis/preparation_audit.json) |
| 병렬 대조군: 유사도 상위 | 5,000 | ChEMBL ID | JH2 447개 기준 최대 Morgan Tanimoto 상위 5,000 | 사용자 지정 비교 집합 크기. 실현된 최저 유사도 약 0.364706은 순위 결과이며 별도 경계가 아님 | [experiment/docking_full/input_manifest.json](../../experiment/docking_full/input_manifest.json) |
| 주 후보·대조군 합집합 | 16,467 | ChEMBL ID | 합집합; 공통 ID 2,855개 한 번 | 14,322 + 5,000 − 2,855 = 16,467; 유사도 전용 추가 ID 2,145 | [experiment/docking_full/input_membership.parquet](../../experiment/docking_full/input_membership.parquet) |
| 도킹 부모 구조 중복 제거 | 16,279 | 고유 model_smiles 구조 | model_smiles 완전 일치; 명시 입체화학·전하 유지 | 추가 별칭 188개를 같은 구조 결과로 연결; 원본 canonical 중복 제거와 다른 단계 | [experiment/docking_full/docking_units.parquet](../../experiment/docking_full/docking_units.parquet) |
| 준비·도킹 성공 | 16,276 | 고유 구조 (16,464 ID) | 유효 새 3D 좌표 및 GNINA 결과 존재 | 3개 준비 실패는 별도 보존. 검증 수용체·22 Å 상자; CNN rescore/exhaustiveness16은 100개 속도시험으로 3일 이내 최고 정밀 조건 | [experiment/docking_full/completion_audit.json](../../experiment/docking_full/completion_audit.json) |
| 포즈 신뢰도 통과 | 7,932 | 고유 구조 (8,005 ID) | 9개 중 CNNscore ≥ 0.80인 포즈 ≥1; 그 중 affinity 최저 포즈 | 재도킹 RMSD 0.771 Å 정답 포즈 CNNscore 0.8034를 참조해 사용자가 0.80 승인. 단일 정답 사례로 전체 정확도를 보장하지 않음 | [experiment/final_candidates/selection_audit.json](../../experiment/final_candidates/selection_audit.json) |
| A 갈래: both 집단 | 1,884 | 고유 구조 | in_primary 및 in_similarity_control 모두 참 | 활성·유사도 두 선별법의 공통 집단; 독립 실험 검증은 아님 | [experiment/docking_analysis/selected_poses_0p8.parquet](../../experiment/docking_analysis/selected_poses_0p8.parquet) |
| B 갈래: 낮은 참조 유사도 | 6,322 | 고유 구조 | max_tanimoto_jh2_447 < 0.40 | 사용자가 지정한 신규성 탐색 경계; Morgan r2/2048/chirality 기준이며 특허·문헌 신규성 보장은 아님 | [experiment/final_candidates/selection_audit.json](../../experiment/final_candidates/selection_audit.json) |
| A 점수 우선 검토 목록 | 10 | 고유 구조 | affinity 오름차순 상위 10개 | 사용자 지정 후속 검토 규모. 절대 affinity 합격점은 만들지 않음 | [experiment/final_candidates/A_score_priority_top10.parquet](../../experiment/final_candidates/A_score_priority_top10.parquet) |
| B 신규성 우선 검토 목록 | 10 | 고유 구조 | affinity 오름차순 상위 10개 | 사용자 지정 후속 검토 규모. 집단 무관; activity_only도 포함 | [experiment/final_candidates/B_novelty_priority_top10.parquet](../../experiment/final_candidates/B_novelty_priority_top10.parquet) |
| 두 갈래 검토 목록 합집합 | 20 | 고유 구조 | 10 + 10; 선택 결과 중복 0 | A/B 후보 풀은 겹칠 수 있으나 실제 상위 10개 목록 간 중복 없음 | [experiment/final_candidates/all_20_candidates.parquet](../../experiment/final_candidates/all_20_candidates.parquet) |
| 용해도 P25 | 13 | 고유 구조 | 교수님 예측 logS ≥ -5.4070321554440035 | 같은 모델의 승인 참조 2,579개 하위25분위; 1,935개(75.03%) 유지. 두 기준 약물 통과; 사용자 최종 승인 | [experiment/solubility_validation/proposed_solubility_policy.json](../../experiment/solubility_validation/proposed_solubility_policy.json) |
| ADMET 보통 | 6 | 고유 구조 | 낮음 선호 백분위 ≤ 98.25513765025204; 높음 선호 ≥ 1.7448623497479616; 30항목 모두 | 승인 참조 1,940/2,579(75.22%)가 30항목을 공동 통과하도록 보정. 맥락 의존 항목 제외; 안전성 인증 아님 | [experiment/admet_ai_full/filter_policy.json](../../experiment/admet_ai_full/filter_policy.json) |
| PAINS 제외 | 5 | 고유 구조 | RDKit PAINS A+B+C 480개 패턴 일치 0 | Baell–Holloway 패턴 기반 간섭 경고; 사용자 제외 승인. 추가 제외 B03(catechol_A); 간섭 실측 확증은 아님 | [experiment/final_candidates/review/pains_matches.csv](../../experiment/final_candidates/review/pains_matches.csv) |
| 최종 후보 확정 | 5 | 고유 구조 | 도킹 LE = −affinity / 중원자 수 ≥ 0.30 | 사용자가 채택한 관례적 LE 기준으로 크기 편향을 보조 점검. 도킹 에너지 대리지표이며 TYK2 실험 임계값은 아님 | [experiment/final_selection/selection_policy.json](../../experiment/final_selection/selection_policy.json) |
| 민감도: ADMET 엄격 + PAINS + LE | 4 | 고유 구조 | ADMET 낮음 선호 ≤ 95.26948429623884; 높음 선호 ≥ 4.7305157037611565; PAINS 0; LE ≥0.30 | 승인 참조 1,291/2,579(50.06%) 공동 유지. 보통 최종 5개와 4개 공통; A07만 제외. 주 결론의 후보 수는 5개 | [experiment/final_selection/sensitivity_strict_4.csv](../../experiment/final_selection/sensitivity_strict_4.csv) |

ID/고유 구조 단위를 구분하고 병렬 A/B 경로를 단일 직선 탈락으로 합치지 않는다. 근거의 성격과 한계는 README에 설명했다.
