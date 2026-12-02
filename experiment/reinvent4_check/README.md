# REINVENT 4 실행 전 점검

## 1차 Git 백업: prior 제외 및 복원

`*.prior`는 로컬에 유지하고 Git 인덱스에서만 제외한다. 공식 metadata 사본 `zenodo_metadata.json`과 설치 감사 `installation_audit.json`은 보존한다.

- 고정 버전 DOI: [10.5281/zenodo.20701824](https://doi.org/10.5281/zenodo.20701824)
- 전체 버전 DOI: [10.5281/zenodo.15641296](https://doi.org/10.5281/zenodo.15641296)
- 파일: `reinvent_pubchem.prior`, 23,528,840 bytes
- MD5: `75052d5e93b2470e9c6684d369704f5f`
- SHA-256: `fe8cd1678452ad292a8f93e97cb19a85959b729e17113e157180d5e69ae89ef3`

새 clone의 프로젝트 루트 PowerShell에서, 기존 파일이 없을 때만 복원한다:

```powershell
$taskPrior = 'experiment/reinvent4_check/reinvent_pubchem.prior'
if (-not (Test-Path -LiteralPath $taskPrior)) {
    Invoke-WebRequest -Uri 'https://zenodo.org/api/records/20701824/files/reinvent_pubchem.prior/content' -OutFile $taskPrior
}
if ((Get-FileHash -LiteralPath $taskPrior -Algorithm MD5).Hash.ToLowerInvariant() -ne '75052d5e93b2470e9c6684d369704f5f') {
    throw 'prior MD5 mismatch'
}
Get-FileHash -LiteralPath $taskPrior -Algorithm SHA256
```

DOI·URL·MD5는 보존된 공식 metadata에서 확인했다. 이번 백업 정리에서는 다운로드를 실행하지 않았다.

기존 **REINVENT 4.8.24** 설치를 확인했다. 새 설치는 필요하지 않다. CLI 버전 조회·Python import·의존성 검사를 수행했다. `pip check`: `No broken requirements found.`.

- 환경: Python 3.11, PyTorch 2.12.0+cu126, CUDA 12.6.
- GPU: **NVIDIA GeForce RTX 4060**, CUDA 인식 true. 작은 CUDA 텐서 생성 성공.
- 로컬 소스 commit: `3cf206ea5b385ac955dc44bbae6063b55ee31e0a`.
- prior: `reinvent_pubchem.prior`, **23,528,840 bytes**, SHA-256 `fe8cd1678452ad292a8f93e97cb19a85959b729e17113e157180d5e69ae89ef3`.
- 기존 Downloads 번들의 prior를 이 폴더로 복사했다. 번들 README의 예상 MD5와 실제 MD5 `75052d5e93b2470e9c6684d369704f5f`가 일치한다.
- **최신 공식 파일 URL의 새 다운로드 성공: False**. 처음 DNS 이름 해석 실패, 개념 레코드 ID로 조합한 파일 URL의 HTTP 404를 기록했다. 공식 API를 조회하면 실제 파일 레코드 `20701824`로 연결된다. 실제 파일 URL의 온라인 다운로드 성공은 확인되지 않았다. 시도별 실패 단계는 installation_audit.json에 남겼다. 기존 prior의 크기·MD5는 이번 세션에 받은 공식 Zenodo metadata와 일치한다.
- **분자 생성·샘플링·학습·최적화는 실행하지 않았다.** prior를 모델로 역직렬화하는 호환성 시험도 수행하지 않았다. 기존 설치와 파일 확보 여부까지 확인한 결과다.

입력: 향후 TOML 설정, prior, 작업별 SMILES/보상 함수. 출력: 향후 생성 SMILES·최적화 점수·로그. 이번 산출물은 설치/네트워크 감사 JSON과 prior 사본뿐이다. REINVENT 자체에 '양성=좋음/유해'라는 고정 판정 방향은 없다. 보상 구성에 따라 방향을 명시해야 하며 TYK2에 특화된 활성 예측 모델로 취급하면 안 된다.

출처: [MolecularAI 공식 REINVENT4](https://github.com/MolecularAI/REINVENT4), [공식 prior Zenodo 기록](https://doi.org/10.5281/zenodo.15641296). 공식 README는 Windows의 GPU 지원을 명시하지만 Linux보다 검증 범위가 제한적이라고 설명한다. 이번 로컬 import와 CUDA 검사는 성공했다.

자원 점검에는 get-available-resources 스킬을 사용했다. 스킬 출처: Kassis et al. (2026), [Scientific Agent Skills](https://doi.org/10.48550/arXiv.2609.00065).
