"""Refresh per-directory regeneration tables and SHA-256 inventories; never stage or commit."""
import csv
import datetime
import hashlib
import json
import os
from pathlib import Path
import subprocess

ROOT = Path(__file__).resolve().parents[1]
AUDIT = ROOT / 'backup_audit'
SKIP = {'.git', '.venv', 'venv', '__pycache__', '.pytest_cache'}
START = '<!-- git-backup-generated:start -->'
END = '<!-- git-backup-generated:end -->'

def files():
    result = []
    for directory, dirs, names in os.walk(ROOT):
        dirs[:] = sorted(d for d in dirs if d not in SKIP)
        result.extend(Path(directory)/n for n in sorted(names))
    return result

def ignored(paths):
    data = b''.join(p.relative_to(ROOT).as_posix().encode()+b'\0' for p in paths)
    run = subprocess.run(['git', 'check-ignore', '--no-index', '-z', '--stdin'], input=data, cwd=ROOT, capture_output=True)
    if run.returncode not in (0, 1):
        raise RuntimeError(run.stderr.decode())
    return set(run.stdout.decode('utf-8').strip('\0').split('\0')) - {''}

def command(path):
    p = path.relative_to(ROOT).as_posix()
    if path.suffix in {'.lock', '.tmp', '.pyc', '.pyo'}:
        return '', 'Runtime temporary file'
    if '/raw/bindingdb/' in p and path.suffix == '.zip':
        return f'Invoke-WebRequest -Uri "https://www.bindingdb.org/rwd/bind/downloads/{path.name}" -OutFile "{p}"', '다운로드 캐시. bindingdb_download_manifest.json의 SHA-256과 대조; 서버에서 같은 버전이 제공되어야 함.'
    if 'chembl_37_id_smiles' in p:
        return 'python scripts/restore_chembl.py --source "원본 ZIP의 경로 또는 HTTPS URL"', 'ChEMBL 사이트에서 받은 원본 ZIP 필요. 사용자 제공 출처는 루트 README 참조; 현재 웹 목록을 내보내면 동일 해시가 보장되지 않음.'
    if 'screen_full/' in p:
        limit = ' --limit 10000' if 'benchmark_10000/' in p else ''
        out = 'experiment/screen_full/benchmark_10000' if limit else 'experiment/screen_full'
        return f'python screen.py chembl_37_id_smiles.zip --out {out}{limit}', '입력 ZIP 복원 후 실행. CSV와 SQLite는 같은 실행에서 생성.'
    if 'full_ro5_screen/' in p:
        return 'python experiment/activity_model/screen_ro5_parquet.py; python experiment/activity_model/repair_ro5_exceptions.py; python experiment/activity_model/summarize_ro5_screen.py', '물성 audit_full.csv 및 보존된 production 모델 필요. 새 clone의 체크포인트 정리 방법은 루트 README 참조.'
    if 'admet_ai_full/' in p:
        return '& experiment/admet_ai/.venv/Scripts/python.exe experiment/admet_ai_full/prepare.py; & experiment/admet_ai/.venv/Scripts/python.exe experiment/admet_ai_full/run_full.py --resume-full; & experiment/admet_ai/.venv/Scripts/python.exe experiment/admet_ai_full/analyze_funnels.py', 'Windows/CUDA, ro5_activity_scores.parquet 필요. 입력 manifest와 체크포인트를 새 실행용으로 분리. 기존 filter_policy.json 유지. 현재 배치 진행 상태와 무관하게 전체 재계산.'
    if '/model_review/' in p:
        return 'python experiment/activity_model/review_model_state.py', '먼저 prepare_enhancement.py와 evaluate_enhancement.py 실행; GPU Python 경로 확인.'
    if '/production/' in p:
        return 'python experiment/activity_model/fit_screening_models.py', 'prepare_enhancement.py로 특징 생성 후 실행; 모델을 재학습하므로 새 clone에서 수행.'
    if p.endswith('_external_scaled.npy') or p.endswith('screening_evaluation_features.npy'):
        return 'python experiment/activity_model/evaluate_enhancement.py', 'prepare_enhancement.py로 특징 생성 후 실행; 보존된 모델/preprocessor 사용.'
    if p.endswith('_scaled.npy'):
        return 'python experiment/activity_model/train_enhancement.py', 'prepare_enhancement.py 실행 후 재학습; 수치/해시는 실행 환경에 따라 달라질 수 있음.'
    if p.endswith('_features.npy'):
        return 'python experiment/activity_model/prepare_enhancement.py', '원본 TXT 및 보존된 BindingDB 데이터/모델 필요.'
    return '', '환경/임시 파일: 계산 결과가 아님'

def sha(path):
    before = path.stat()
    with path.open('rb') as f:
        digest = hashlib.file_digest(f, 'sha256').hexdigest()
    after = path.stat()
    if (before.st_size, before.st_mtime_ns) != (after.st_size, after.st_mtime_ns):
        raise RuntimeError(f'File changed during hashing; rerun after calculation settles: {path}')
    return digest

def main():
    if '# Phase 1:' in (ROOT/'.gitignore').read_text(encoding='utf-8'):
        raise SystemExit('Phased backup: use python scripts/stage_backup.py. Historical excluded-file hashes are retained; phase-2 data verification is in scripts/package_docking_backup.py.')
    AUDIT.mkdir(exist_ok=True)
    paths = files()
    excluded = ignored(paths)
    grouped = {}
    for p in paths:
        if p.relative_to(ROOT).as_posix() in excluded:
            cmd, note = command(p)
            if cmd:
                grouped.setdefault(p.parent, []).append((p, cmd, note))
    for parent, entries in grouped.items():
        readme = parent/'README.md'
        old = readme.read_text(encoding='utf-8') if readme.exists() else '# 재생성 안내\n'
        if START in old:
            left, rest = old.split(START, 1)
            old = left.rstrip() + rest.split(END, 1)[1]
        rows = ['\n\n'+START, '## GitHub에서 제외한 파일 재생성', '', '아래 명령은 **프로젝트 루트의 PowerShell**에서 실행한다. 각 파일은 표시된 명령으로 재생성된다. 선행 입력·환경·새 clone의 체크포인트 처리 방법은 루트 `README.md`를 먼저 확인한다. 원본 파일은 로컬에서 삭제하지 않았다. SHA-256은 루트 `backup_audit/excluded_files.csv`에 기록한다.', '', '| 파일 | 바이트 | 재생성 명령 | 조건 |', '|---|---:|---|---|']
        for p, cmd, note in entries:
            rows.append(f'| `{p.name}` | {p.stat().st_size} | `{cmd}` | {note} |')
        rows.append(END+'\n')
        readme.write_text(old.rstrip()+'\n'.join(rows), encoding='utf-8')
    paths = files()
    excluded = ignored(paths)
    selected = [p for p in paths if p.relative_to(ROOT).as_posix() not in excluded]
    oversize = [str(p.relative_to(ROOT)) for p in selected if p.stat().st_size > 100_000_000]
    protected = [p for p in paths if p.suffix.lower() in {'.py','.ps1','.sh','.ipynb','.png','.pdf','.md'} or any(s in p.name.lower() for s in ('14322','counts','metrics','summary','provenance','threshold_counts'))]
    missing = [str(p.relative_to(ROOT)) for p in protected if p.relative_to(ROOT).as_posix() in excluded]
    if oversize or missing:
        raise RuntimeError(f'Oversize={oversize}; protected ignored={missing}')
    with (AUDIT/'excluded_files.csv').open('w', encoding='utf-8-sig', newline='') as f:
        w = csv.writer(f); w.writerow(['path','bytes','sha256','regenerate_command','note'])
        for p in paths:
            if p.relative_to(ROOT).as_posix() in excluded:
                cmd, note = command(p)
                if cmd:
                    w.writerow([p.relative_to(ROOT).as_posix(),p.stat().st_size,sha(p),cmd,note])
    # Avoid a circular hash: audit outputs are not included in their own manifest.
    with (AUDIT/'commit_files_sha256.csv').open('w', encoding='utf-8-sig', newline='') as f:
        w = csv.writer(f); w.writerow(['path','bytes','sha256'])
        for p in selected:
            if AUDIT not in p.parents:
                w.writerow([p.relative_to(ROOT).as_posix(),p.stat().st_size,sha(p)])
    local_bytes = sum(p.stat().st_size for p in ROOT.rglob('*') if p.is_file() and '.git' not in p.relative_to(ROOT).parts)
    paths = files(); excluded = ignored(paths)
    selected = [p for p in paths if p.relative_to(ROOT).as_posix() not in excluded]
    report = dict(measured_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(), local_bytes_excluding_git=local_bytes,
        selected_files=len(selected), selected_bytes_excluding_this_report=sum(p.stat().st_size for p in selected if p != AUDIT/'size_report.json'),
        limit_bytes=100_000_000, oversize_selected=oversize, protected_ignored=missing,
        protected_files_checked=len(protected), notes=['Decimal GB = 1,000,000,000 bytes; working-tree bytes, not compressed Git objects.', 'Audit files excluded from self-hashing. Existing per-run audit records preserved.', 'Live pipeline may change files after this measurement. Refresh this script before staging.'])
    (AUDIT/'size_report.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    print(json.dumps(report,ensure_ascii=False,indent=2))

if __name__ == '__main__':
    main()
