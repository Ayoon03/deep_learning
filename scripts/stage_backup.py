"""Stage a backup and hash the captured Git blobs, even if a pipeline is still writing."""
import csv
import datetime
import hashlib
import json
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]

def main():
    policy = (ROOT/'.gitignore').read_text(encoding='utf-8')
    phase = 2 if '# Phase 2:' in policy else 1 if '# Phase 1:' in policy else 0
    if not phase:
        subprocess.run([sys.executable, str(ROOT/'scripts/prepare_git_audit.py')], cwd=ROOT, check=True)
    # Keep historical excluded hashes; phase-specific package audits validate
    # the data. Never reopen ignored runtime files or re-add progress.json.
    subprocess.run(['git', 'add', '.'], cwd=ROOT, check=True)
    ignored_staged = subprocess.check_output(['git','ls-files','-ci','--exclude-standard','-z'],cwd=ROOT)
    if ignored_staged:
        raise RuntimeError('Ignored files remain staged; remove them with git rm --cached before backing up')
    entries = []
    for record in subprocess.check_output(['git','ls-files','-s','-z'],cwd=ROOT).split(b'\0'):
        if record:
            meta, name = record.split(b'\t',1)
            entries.append((meta.split()[1].decode(),name.decode('utf-8')))
    proc = subprocess.Popen(['git','cat-file','--batch'],cwd=ROOT,stdin=subprocess.PIPE,stdout=subprocess.PIPE)
    total = 0
    rows = []
    for oid, name in entries:
        proc.stdin.write((oid+'\n').encode()); proc.stdin.flush()
        header = proc.stdout.readline().split()
        if len(header)!=3 or header[1]!=b'blob':
            raise RuntimeError(f'Unexpected Git object: {name}')
        size = int(header[2]); data = proc.stdout.read(size)
        if len(data)!=size or proc.stdout.read(1)!=b'\n':
            raise RuntimeError('Truncated Git blob')
        if size>100_000_000:
            raise RuntimeError(f'Oversized staged file: {name}')
        if name!='backup_audit/size_report.json': total += size
        if not name.startswith('backup_audit/'):
            rows.append((name,size,hashlib.sha256(data).hexdigest()))
    proc.stdin.close()
    if proc.wait()!=0: raise RuntimeError('git cat-file failed')
    manifest=ROOT/'backup_audit/commit_files_sha256.csv'
    previous_size=manifest.stat().st_size
    with manifest.open('w',encoding='utf-8-sig',newline='') as f:
        writer=csv.writer(f);writer.writerow(['path','bytes','sha256']);writer.writerows(rows)
    total += manifest.stat().st_size-previous_size
    report_path=ROOT/'backup_audit/size_report.json'
    report=json.loads(report_path.read_text(encoding='utf-8'))
    report.update(selected_files=len(entries),selected_bytes_excluding_this_report=total,
        manifest_source='Git index blobs captured by stage_backup.py; live working files may already differ',
        staged_manifest_entries=len(rows),
        staged_measured_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),
        phase1=(phase==1),phase=phase,
        local_size_note='local_bytes_excluding_git and measured_utc describe the earlier disk inventory; staged counts and bytes are current')
    report_path.write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    subprocess.run(['git','add','--','backup_audit'],cwd=ROOT,check=True)
    print(json.dumps(dict(staged_files=len(entries),staged_bytes=total+report_path.stat().st_size,
        sha256_entries=len(rows),commit_created=False,push_performed=False),indent=2))

if __name__=='__main__': main()
