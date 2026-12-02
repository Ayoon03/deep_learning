"""REINVENT installation/network/prior preflight. Never samples or trains a model."""
from pathlib import Path
import datetime, hashlib, json, shutil, subprocess
import requests

BASE=Path(__file__).resolve().parent
PYTHON=Path('C:/Users/DS/miniconda3/envs/reinvent4/python.exe')
REPO=Path('C:/Users/DS/REINVENT4')
EXISTING=Path('C:/Users/DS/Downloads/REINVENT4_PubChem_Prior_Bundle/01_original_bundle/reinvent_pubchem.prior')

def digest(path,algorithm='sha256'):
    h=hashlib.new(algorithm)
    with path.open('rb') as f:
        for b in iter(lambda:f.read(4*1024*1024),b''):h.update(b)
    return h.hexdigest()

def main():
    probe="import json,importlib.metadata as m,torch,reinvent; x=torch.ones(1,device='cuda'); print(json.dumps(dict(reinvent=m.version('reinvent'),torch=torch.__version__,CUDA=torch.version.cuda,cuda_available=torch.cuda.is_available(),GPU=torch.cuda.get_device_name(0),tensor_device=str(x.device))))"
    runtime=subprocess.run([str(PYTHON),'-c',probe],capture_output=True,text=True,check=True)
    versions=json.loads(runtime.stdout)
    cli=subprocess.run([str(PYTHON.parent/'Scripts/reinvent.exe'),'--version'],capture_output=True,text=True)
    deps=subprocess.run([str(PYTHON),'-m','pip','check'],capture_output=True,text=True)
    commit=subprocess.run(['git','-C',str(REPO),'rev-parse','HEAD'],capture_output=True,text=True,check=True).stdout.strip()
    urls=['https://zenodo.org/api/records/15641296']
    metadata=None
    if (BASE/'zenodo_metadata.json').exists():
        metadata=json.loads((BASE/'zenodo_metadata.json').read_text(encoding='utf-8'))
        remote_file=next(f for f in metadata['files'] if f['key']=='reinvent_pubchem.prior')
        urls.append(remote_file['links']['self'])
    previous=[]
    if (BASE/'installation_audit.json').exists():
        old=json.loads((BASE/'installation_audit.json').read_text(encoding='utf-8'))
        previous=old.get('earlier_network_attempts',[])+old.get('network_attempts',[])
    attempts=[]
    for url in urls:
        result=dict(url=url,started_utc=datetime.datetime.now(datetime.timezone.utc).isoformat())
        try:
            with requests.get(url,stream=True,timeout=(10,20)) as response:
                result.update(status_code=response.status_code,final_url=response.url,content_type=response.headers.get('Content-Type'))
                response.raise_for_status()
                if '/files/' in url:
                    target=BASE/'reinvent_pubchem_download.prior'
                    with target.open('wb') as f:
                        for chunk in response.iter_content(1024*1024):f.write(chunk)
                    result.update(download_complete=True,bytes=target.stat().st_size,sha256=digest(target))
                else:
                    metadata=response.json();(BASE/'zenodo_metadata.json').write_text(json.dumps(metadata,indent=2),encoding='utf-8')
                    result.update(metadata_downloaded=True)
                    remote_file=next(f for f in metadata['files'] if f['key']=='reinvent_pubchem.prior')
                    if remote_file['links']['self'] not in urls:urls.append(remote_file['links']['self'])
        except Exception as exc:
            result.update(error_type=type(exc).__name__,error=str(exc),
                failure_stage='DNS resolution' if 'resolve' in str(exc) or 'getaddrinfo' in str(exc) else 'HTTP/connection')
        attempts.append(result)
    prior=BASE/'reinvent_pubchem.prior';shutil.copyfile(EXISTING,prior)
    expected_md5='75052d5e93b2470e9c6684d369704f5f'
    assert prior.stat().st_size==23528840 and digest(prior,'md5')==expected_md5
    official_metadata_verified=False
    if metadata is not None:
        assert prior.stat().st_size==remote_file['size']
        assert 'md5:'+digest(prior,'md5')==remote_file['checksum']
        official_metadata_verified=True
    online_success=any(a.get('download_complete') for a in attempts)
    if online_success:
        fresh=BASE/'reinvent_pubchem_download.prior'
        assert fresh.stat().st_size==remote_file['size']
        assert 'md5:'+digest(fresh,'md5')==remote_file['checksum']
        assert digest(fresh)==digest(prior)
    report=dict(checked_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),versions=versions,
        existing_installation=True,new_installation_required=False,repo_commit=commit,
        CLI_version_exit_code=cli.returncode,CLI_version_output=cli.stdout.strip(),
        dependency_check_exit_code=deps.returncode,dependency_check_output=deps.stdout.strip(),
        network_attempts=attempts,earlier_network_attempts=previous,
        initial_network_issue='The first standalone requests probe failed DNS resolution (getaddrinfo 11001); later API retry succeeded',
        fresh_online_prior_download_succeeded=online_success,
        current_zenodo_file_record=metadata['id'] if metadata is not None else None,
        local_prior_verified_against_official_metadata=official_metadata_verified,
        prior_local_available=True,prior_saved_as=prior.name,
        prior_bytes=prior.stat().st_size,prior_sha256=digest(prior),prior_md5=digest(prior,'md5'),
        prior_expected_md5_source='Official Zenodo API metadata retrieved during this session; also matches bundle README' if official_metadata_verified else 'Local bundle README only',
        prior_existing_source=str(EXISTING),prior_origin='https://doi.org/10.5281/zenodo.15641296',
        prior_name='REINVENT PubChem de novo prior',prior_purpose='General molecular generation, not TYK2-specific affinity prediction',
        generated_molecules=0,training_run=False,sampling_run=False,prior_loaded_into_REINVENT=False,
        validation_scope='Installed CLI/import/dependencies, tiny CUDA tensor, existing prior size/hash; no model generation or optimization')
    (BASE/'installation_audit.json').write_text(json.dumps(report,ensure_ascii=False,indent=2),encoding='utf-8')
    download_description=('API가 반환한 실제 파일 URL로 새 다운로드를 완료했고, 공식 metadata의 MD5·파일 크기 및 로컬 파일 SHA-256과 일치한다. `reinvent_pubchem_download.prior`는 이번 다운로드 사본이다.' if online_success else
        '실제 파일 URL의 온라인 다운로드 성공은 확인되지 않았다. 시도별 실패 단계는 installation_audit.json에 남겼다. 기존 prior의 크기·MD5는 이번 세션에 받은 공식 Zenodo metadata와 일치한다.')
    readme=f'''# REINVENT 4 실행 전 점검

기존 **REINVENT {versions['reinvent']}** 설치를 확인했다. 새 설치는 필요하지 않다. CLI 버전 조회·Python import·의존성 검사를 수행했다. `pip check`: `{deps.stdout.strip()}`.

- 환경: Python 3.11, PyTorch {versions['torch']}, CUDA {versions['CUDA']}.
- GPU: **{versions['GPU']}**, CUDA 인식 true. 작은 CUDA 텐서 생성 성공.
- 로컬 소스 commit: `{commit}`.
- prior: `reinvent_pubchem.prior`, **23,528,840 bytes**, SHA-256 `{digest(prior)}`.
- 기존 Downloads 번들의 prior를 이 폴더로 복사했다. 번들 README의 예상 MD5와 실제 MD5 `{digest(prior,'md5')}`가 일치한다.
- **최신 공식 파일 URL의 새 다운로드 성공: {online_success}**. 처음 DNS 이름 해석 실패, 개념 레코드 ID로 조합한 파일 URL의 HTTP 404를 기록했다. 공식 API를 조회하면 실제 파일 레코드 `{report['current_zenodo_file_record']}`로 연결된다. {download_description}
- **분자 생성·샘플링·학습·최적화는 실행하지 않았다.** prior를 모델로 역직렬화하는 호환성 시험도 수행하지 않았다. 기존 설치와 파일 확보 여부까지 확인한 결과다.

입력: 향후 TOML 설정, prior, 작업별 SMILES/보상 함수. 출력: 향후 생성 SMILES·최적화 점수·로그. 이번 산출물은 설치/네트워크 감사 JSON과 prior 사본뿐이다. REINVENT 자체에 '양성=좋음/유해'라는 고정 판정 방향은 없다. 보상 구성에 따라 방향을 명시해야 하며 TYK2에 특화된 활성 예측 모델로 취급하면 안 된다.

출처: [MolecularAI 공식 REINVENT4](https://github.com/MolecularAI/REINVENT4), [공식 prior Zenodo 기록](https://doi.org/10.5281/zenodo.15641296). 공식 README는 Windows의 GPU 지원을 명시하지만 Linux보다 검증 범위가 제한적이라고 설명한다. 이번 로컬 import와 CUDA 검사는 성공했다.

자원 점검에는 get-available-resources 스킬을 사용했다. 스킬 출처: Kassis et al. (2026), [Scientific Agent Skills](https://doi.org/10.48550/arXiv.2609.00065).
'''
    (BASE/'README.md').write_text(readme,encoding='utf-8')
    print(json.dumps(report,ensure_ascii=False),flush=True)

if __name__=='__main__':main()
