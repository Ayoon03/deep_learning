# REINVENT 4: 최종 5개에서 구조 확장 (실행 구성, 후보 미확정)

> **2026-12-07 후속 완료:** 생성20,000개·도킹1,000개(9000포즈) 완료 후, CNNscore≥0.80 통과946개에 기존 최종기준을 적용해 **568개·골격168종**이 통과했다. [동일 기준 적용 보고서](final_filter/README.md), [전체 목록](final_filter/passed_candidates.html), [두 트랙 깔때기](final_filter/tracks_side_by_side.html). 아래는 최초 실행 설계이며 원래 생성·도킹 결과는 그대로다. 생성 후보 확정은 하지 않았다.

최종 A01·A07·A09·A10·B10을 조건으로 Mol2Mol 유사체를 생성한다. **이 실험은 기존 최종 5개를 대체하거나 생성 후보를 확정하지 않는다.** 진행 상태는 [progress.json](progress.json), 완료 후 실제 결과는 [analysis/README.md](analysis/README.md)에 기록된다. 완료 파일이 없으면 아직 완료되지 않은 것이다.

## 실행 범위와 고정 입력

- 프로젝트: `C:/Users/DS/deep-learning/기말 과제`.
- REINVENT **4.8.24**, 설치 소스 commit `3cf206ea5b385ac955dc44bbae6063b55ee31e0a`.
- GPU: NVIDIA RTX 4060, PyTorch **2.12.0+cu126**, CUDA 12.6. 실제 Mol2Mol 생성·RL 시험 성공.
- Mol2Mol prior: `pubchem_ecfp4_with_count_with_rank_reinvent4_dict_voc.prior`, **81,205,029 bytes**.
- MD5 `97a16081c3b5897b9e900d2f448e0bf6`; SHA-256 `3bdf03adb4e77f21a1d344adcb8b2e18f06004cf9b9f276e412c5a7c4468ea31`.
- Zenodo API 파일 요청은 HTTP 504 3회, 레코드 파일 주소는 read timeout으로 실패했다. 공식 REINVENT4 저장소에서 priors 제거 직전 commit `ae35395b7a65891a362468f797fa39a00b3b2f24`의 파일을 받았고, 동결 Zenodo 20701824 메타데이터의 크기·MD5와 일치했다. URL·시각·해시는 [prior_manifest.json](priors/prior_manifest.json)에 있다.
- 생성 seed 기본값 **20261206**. RL chunk i는 `20261206+i`, sampling round i는 `20262206+i`. 도킹 seed는 원래의 **20261130**.
- 출발 구조와 세 점수: [seed_structures.csv](seed_structures.csv), 실제 Mol2Mol 입력 [seeds.smi](seeds.smi).
- 수치·경로·모델 해시·선별 규칙 전체: [run_policy.json](run_policy.json). 실행 시 소스 파일과 설정 해시도 고정한다.

## 생성 및 점수 함수

**혼합 MLP는 재학습하지 않는다.** 기존 production 체크포인트와 scaler를 읽기만 하며 `eval`, `requires_grad=False`, `inference_mode`를 적용했다. RL은 Mol2Mol 생성기의 agent 가중치만 갱신하고 prior를 고정한다. 도킹은 RL 점수에 포함하지 않는다. 전달 학습이나 새로운 활성 모델 학습은 없다.

기존 특징 환경인 Python 3.14 / RDKit **2026.03.6**에서 Morgan 반지름2·2048비트·chirality와 기존16개 물성을 그대로 계산한다. 원래와 같은 descriptor-first 순서 및 float32 scaler 반올림을 사용한다. CPU PyTorch **2.15.0+cpu**로 고정 MLP를 추론하며, 최종5개 대조 최대 오차 **1.1920928955078125e-7**로 기존 CUDA 점수를 재현했다. [검증 JSON](frozen_model_validation.json).

| 성분 | 입력·방향 | 0–1 보상 변환 |
|---|---|---|
| 활성 | 기존 혼합 MLP 점수, 높을수록 선호 | 그대로 |
| Ro5 | MW>500, cLogP>5, HBD>5, HBA>10의 위반 수 v, 적을수록 선호 | `1/(1+v)` |
| PAINS | 기존 RDKit PAINS A+B+C 480패턴 | 매칭 없음1, 매칭 있음0 |
| SA | RDKit의 기존 Ertl–Schuffenhauer SA score, 낮을수록 합성 접근성 선호 | `clip((10-SA)/9,0,1)` |

총 보상은 네 성분의 **동일 가중 기하평균**이다. 임의의 SA 합격점을 추가하지 않았다. 동일 가중치와 단조 변환은 이번 생성 실험의 명시적 최적화 설계이며 실험적으로 검증된 합격 경계가 아니다. 활성 점수는 무작위 배경을 가정 음성으로 학습한 순위 점수로, 보정된 활성 확률이 아니다. SA 역시 실제 합성 경로·성공률을 입증하지 않는다.

- DAP 공식 기본값: sigma128, learning rate0.0001, temperature1.0, multinomial sampling.
- 5개 부모 × batch8 = **step당40개**, 10step씩5chunk = **총50step**의 제한된 RL 예산.
- 별도 다양성 보상이나 새 예측기를 추가하지 않는다. 이는 최적화 수렴을 입증하는 실험이 아니다.
- REINVENT 기본 처리에 따라 무효·같은 step 내 중복 출력은 RL에서0점으로 처리될 수 있다. 원본 CSV에 이 상태를 남긴다.
- 이후 round마다 부모당1,000개씩5,000회 샘플링하고, **유효 고유 부모 구조20,000개**를 목표로 한다. 최대100,000회 시도 후 고유 구조10,000개 미만이면 필터를 완화하지 않고 중단한다.
- 유효 고유 구조가 목표를 초과하면 점수와 무관한 부모별 round-robin으로20,000개를 고른다. 모든 무효·중복·초과 원본은 sampling CSV와 `sampling_occurrences.parquet`에 보존한다. RL 탐색 CSV는 별도 보존하며 최종 agent 샘플20,000개와 혼합하지 않는다.
- 원본 생성 SMILES의 금속·dummy atom 여부를 정규화 전에 기록한다. 같은 부모 구조라도 유기성 규칙을 통과한 원본 발생이 한 번 이상 있어야 유기 후보로 인정한다. 염의 금속 반대이온이 부모 정규화로 사라졌다는 이유만으로 통과시키지 않는다.

## 신규성 및 도킹 대상

최종 agent의 유효 고유 생성 구조에 아래 규칙을 순서대로 적용한다.

1. 점수 계산 성공.
2. 혼합 MLP ≥0.10.
3. Ro5 위반 ≤1 (기존 전수 스크리닝 규칙).
4. 기존과 같은 유기 화합물 정의.
5. PAINS 패턴 매칭 없음.
6. **ChEMBL37 전체2,897,819행에 해당 부모/연결 구조 없음**.

ChEMBL 비교는 이미 계산된 Ro5 2,501,912개의 model_smiles를 재사용하고, 나머지395,907행(비Ro5·염·별칭·무효 구조 포함)도 원본 audit에서 검사한다. 25,000행 체크포인트와 전체 행 coverage를 대조한다. 유효한 참조 구조를 처리하지 못하면 신규라고 판정하지 않고 멈춘다.

부모 정규화는 기존 FragmentParent+Uncharger를 재사용한다. 정확한 isomeric 부모 구조뿐 아니라 **입체·동위원소를 제거한 연결 구조가 ChEMBL에 있어도 제외**한다. 따라서 단순 입체표기 차이를 신규라고 세지 않는다. 기존 정규화 외의 전체 tautomer 동치 검색이나 PubChem·특허·문헌 전체 검색은 수행하지 않는다. “신규”는 이 정의에 따른 ChEMBL37 부재를 뜻하며 세계 최초 구조라는 뜻이 아니다.

통과 구조를 **총 보상 내림차순 → 활성 내림차순 → SA 오름차순 → SMILES**로 정렬해 상위1,000개를 도킹한다. 1,000개 미만이면 부족 수를 명시하고 실제 통과 구조만 도킹하며 기준을 낮추지 않는다. 부모별 도킹 할당량을 강제하지 않는다. 용해도·ADMET은 이번 생성 필터에 넣지 않는다.

## 도킹·비교 및 체크포인트

- 기존 수용체 `experiment/receptor/8S9A_A_receptor.pdb`.
- 중심 `[9.3595, -36.2905, 26.556]`, 크기22×22×22Å. 기존 JSON 및 GNINA 상자 텍스트 일치 검사.
- 기존 GNINA **v1.3.3**, image digest `sha256:9da3dc61eef272cecb60798933a9a977d028c47024845fdf1f05a941ce5e25a2`.
- CNN `rescore`, exhaustiveness16, CPU16, seed20261130, num_modes9.
- 기존 ETKDG/MMFF 준비 코드를 그대로 재사용하고 새3D에서 시작한다. 원래 도킹 RDKit **2026.09.2** 환경을 사용한다.
- 생성 SMILES에 입체 중심이 지정되지 않은 경우 가능한 모든 입체이성질체를 열거하지 않는다. 저장된 단일3D 준비 결과에 대한 도킹 비교로 해석해야 한다.
- 100개 샤드, multi-SDF 입력, 전용 컨테이너 재사용. 반환된 모든 포즈를 `.sdf.gz`로 보존한다. GNINA가9개보다 적게 반환한 경우 개수를 기록하고 가짜 포즈를 채우지 않는다.
- 실패 원인·입력ID=성공∪실패 대조. 중단된 job의 완성 포즈 그룹은 보존하고 미완성만 재시도한다.
- 약1.7시간/1,000개는 이전 작업에 근거한 사용자 예상이며 생성 구조의 실제 처리 시간으로 보장하지 않는다. 준비·신규성 검사·생성 시간은 별도다.

완료 후 동일하게 **CNNscore≥0.80인 포즈 중 affinity 최저**를 고른 결과를 기존5개와 비교한다. 필터 없는 best-affinity 포즈는 민감도로 별도 제공한다. affinity·CNNaffinity·LE 분포와 각 출발 구조/기존5개 대비 개선 수, 전체 유효 생성 → 신규 통과 → 도킹 → CNN 통과의 Bemis–Murcko 골격 수를 기록한다. 5개 기준점과 생성 집합의 표본 수·선별 차이를 명시한다. 개선된 도킹 값이 약효·선택성·안전성 개선을 입증하지는 않는다.

완료 후 그림은160mm PDF/600dpi PNG와 원자료 표로 저장한다. `final_selection/`의 확정5개와 원래 모델·도킹 결과는 수정하지 않는다.

## 시작·재개

프로젝트 루트 PowerShell:

```powershell
& '.\experiment\reinvent4_expansion\start.ps1'
Get-Content '.\experiment\reinvent4_expansion\progress.json'
```

프로세스 잠금으로 중복 supervisor를 막고, job wrapper의 PID·생성 시각·완료코드를 저장해 살아 있는 REINVENT 작업을 중복 실행하지 않는다. RL은 마지막으로 **완료된10step chunk**부터 이어진다. 공식 CLI 체크포인트는 Adam/RNG 상태를 보존하지 않으므로 각 chunk마다 optimizer를 새로 만들도록 처음부터 설계했다. 중간 chunk가 끊기면 그 chunk 입력 가중치와 seed로 재실행하며, 완전히 동일한 연속50step 학습이라고 주장하지 않는다. GPU 연산의 비트 단위 재현도 보장하지 않는다.

완료된 sampling round·채점1,000개 batch·ChEMBL25,000행·도킹100개 shard는 해시를 확인하고 재사용한다. 전원이 끊기거나 재부팅되면 위 시작 명령으로 재개한다. 실행 중 시스템 유휴 절전만 방지하며 사용자 종료·재부팅을 막지 않는다.

Git에는 원자료 표·설정·감사·압축 포즈를 포함하고, 다운로드 prior·RL가중치 체크포인트·TensorBoard·압축 전 SDF는 로컬에 보존한다. 새 clone에서는 아래 공식 파일로 prior를 복원하고 `priors/prior_manifest.json`의 크기·MD5·SHA-256을 검증한다. 로컬 모델 체크포인트가 없는 clone에서 완료 chunk를 단순 재개할 수는 없으며, 별도 실행 디렉터리에서 설정에 따라 재생성해야 한다.

```powershell
$taskPrior = 'experiment/reinvent4_expansion/priors/pubchem_ecfp4_with_count_with_rank_reinvent4_dict_voc.prior'
if (-not (Test-Path -LiteralPath $taskPrior)) {
    Invoke-WebRequest -Uri 'https://raw.githubusercontent.com/MolecularAI/REINVENT4/ae35395b7a65891a362468f797fa39a00b3b2f24/priors/pubchem_ecfp4_with_count_with_rank_reinvent4_dict_voc.prior?full=1' -OutFile $taskPrior
}
if ((Get-FileHash -LiteralPath $taskPrior -Algorithm SHA256).Hash.ToLowerInvariant() -ne '3bdf03adb4e77f21a1d344adcb8b2e18f06004cf9b9f276e412c5a7c4468ea31') {
    throw 'Mol2Mol prior SHA-256 mismatch'
}
```

## 출처

- [공식 REINVENT4](https://github.com/MolecularAI/REINVENT4), [공식 RL 설정 설명](https://github.com/MolecularAI/REINVENT4/blob/main/contrib/reinvent-doc/tutorials/rl.md).
- [Loeffler et al., REINVENT4, J. Cheminformatics2024](https://doi.org/10.1186/s13321-024-00812-5).
- [공식 prior 동결 기록](https://doi.org/10.5281/zenodo.20701824), [실제 받은 공식 GitHub 파일](https://raw.githubusercontent.com/MolecularAI/REINVENT4/ae35395b7a65891a362468f797fa39a00b3b2f24/priors/pubchem_ecfp4_with_count_with_rank_reinvent4_dict_voc.prior).
- [RDKit SA score 구현·출처](https://github.com/rdkit/rdkit/tree/master/Contrib/SA_Score).
- RDKit·자원 점검·scientific-visualization 스킬을 사용했다. Kassis, Agarwal, He, Patel & Brueckner(2026), [Scientific Agent Skills](https://doi.org/10.48550/arXiv.2609.00065).
