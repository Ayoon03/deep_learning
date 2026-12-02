# PyStow Data Directory

## GitHub 백업과 재다운로드

이 폴더는 다운로드 캐시여서 README만 커밋한다. 백업 시점에는 ChEMBL SQLite 파일이 없으며 이전 다운로드 실패 기록은 상위 `sqlite_download_status.json`에 보존한다. 실제 활성 모델 학습은 BindingDB 자료를 사용하므로 이 SQLite가 필수 입력은 아니다.

프로젝트 루트에서 ChEMBL 37 SQLite 캐시를 다시 받으려면 다음을 실행한다. 원래 기록된 요청 명령을 재현하며, 원격 파일 가용성은 별도 조건이다.

```powershell
python -m pip install chembl-downloader
$env:PYSTOW_HOME = (Join-Path (Get-Location) 'experiment/activity_model/downloads')
python -c "import chembl_downloader; chembl_downloader.download_extract_sqlite(version='37')"
```

원본 구조 ZIP/TXT 복원은 루트 README의 `scripts/restore_chembl.py` 명령을 따른다. SQLite 다운로드와 수업용 구조 ZIP은 서로 다른 입력이다.

This directory is used by [`pystow`](https://github.com/cthoyt/pystow) as a
reproducible location to store and access data.

### ⚙️️ Configuration

By default, data is stored in the `$HOME/.data` directory. By default, the `<app>`
app will create the `$HOME/.data/<app>` folder.

If you want to use an alternate folder name to `.data` inside the home directory,
you can set the `PYSTOW_NAME` environment variable. For example, if you set
`PYSTOW_NAME=mydata`, then the following code for the `pykeen` app will
create the `$HOME/mydata/pykeen/` directory:

```python
import os
import pystow

# Only for demonstration purposes. You should set environment
# variables either with your .bashrc or in the command line REPL.
os.environ['PYSTOW_NAME'] = 'mydata'

# Get a directory (as a pathlib.Path) for ~/mydata/pykeen
pykeen_directory = pystow.join('pykeen')
```

If you want to specify a completely custom directory that isn't relative to
your home directory, you can set the `PYSTOW_HOME` environment variable. For
example, if you set `PYSTOW_HOME=/usr/local/`, then the following code for
the `pykeen` app will create the `/usr/local/pykeen/` directory:

```python
import os
import pystow

# Only for demonstration purposes. You should set environment
# variables either with your .bashrc or in the command line REPL.
os.environ['PYSTOW_HOME'] = '/usr/local/'

# Get a directory (as a pathlib.Path) for /usr/local/pykeen
pykeen_directory = pystow.join('pykeen')
```

Note: if you set `PYSTOW_HOME`, then `PYSTOW_NAME` is disregarded.

