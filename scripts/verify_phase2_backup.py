"""Verify staged phase-2 evidence and SHA-256; write a non-circular audit report."""
from pathlib import Path
import collections,csv,datetime,hashlib,io,json,subprocess
import pandas as pd
ROOT=Path(__file__).resolve().parents[1]
BASE=ROOT/'experiment/docking_full'
def git(*args):return subprocess.check_output(['git',*args],cwd=ROOT)
def staged_table(name):return pd.read_parquet(io.BytesIO(git('show',':experiment/docking_full/'+name)))
def main():
    entries={}
    for row in git('ls-files','-s','-z').split(b'\0'):
        if row:
            meta,name=row.split(b'\t',1);entries[name.decode()]=meta.split()[1].decode()
    assert not git('ls-files','-ci','--exclude-standard','-z')
    manifest={r['path']:r for r in csv.DictReader(io.StringIO(git('show',':backup_audit/commit_files_sha256.csv').decode('utf-8-sig')))}
    assert manifest.keys()=={n for n in entries if not n.startswith('backup_audit/')}
    proc=subprocess.Popen(['git','cat-file','--batch'],cwd=ROOT,stdin=subprocess.PIPE,stdout=subprocess.PIPE)
    total=0;largest=('',0)
    for name,oid in entries.items():
        proc.stdin.write((oid+'\n').encode());proc.stdin.flush();header=proc.stdout.readline().split();size=int(header[2])
        data=proc.stdout.read(size);assert proc.stdout.read(1)==b'\n';total+=size
        assert size<=100_000_000,name
        if size>largest[1]:largest=(name,size)
        if name in manifest:
            assert size==int(manifest[name]['bytes']) and hashlib.sha256(data).hexdigest()==manifest[name]['sha256'],name
    proc.stdin.close();assert proc.wait()==0
    assert total<1_000_000_000,'Stop: staged tree exceeds 1 GB'
    prefix='experiment/docking_full/'
    for n in ['record_results.parquet','unit_results.parquet','all_pose_metrics.parquet','top1_pose_metrics.parquet','failed_molecules.parquet',
              'completion_audit.json','summary_validation.json','figures/score_distributions.png','figures/score_distributions.pdf',
              'backup_phase2/prepared_inputs.sdf','backup_phase2/prepared_inputs_index.parquet','backup_phase2/preparation_with_attempts.parquet',
              'backup_phase2/input_ID_reconciliation.parquet','backup_phase2/input_ID_reconciliation.json','backup_phase2/failed_IDs_and_reasons.csv',
              'backup_phase2/compression_audit.json','backup_phase2/attempt_comparison_audit.json','backup_phase2/package_audit.json']:
        assert prefix+n in entries,n
    for folder in sorted((BASE/'shards').glob('shard-*')):
        for name in ['poses.sdf.gz','results.parquet','pose_metrics.parquet','completion.json','attempts.json']:
            assert (folder/name).relative_to(ROOT).as_posix() in entries
    raw=[n for n in entries if n.startswith(prefix+'inputs/') or n.startswith(prefix+'preparation/') or (n.startswith(prefix+'shards/') and n.endswith('.sdf'))]
    assert not raw,raw
    assert prefix+'all_poses.sdf' not in entries
    inputs=staged_table('input_membership.parquet');results=staged_table('record_results.parquet');failures=staged_table('failed_molecules.parquet')
    a=set(inputs.chembl_id);b=set(results.loc[results.status=='success','chembl_id']);c=set(results.loc[results.status=='failed','chembl_id'])
    assert inputs.chembl_id.is_unique and results.chembl_id.is_unique
    assert a==set(results.chembl_id)==b|c and not b&c and (len(a),len(b),len(c))==(16467,16464,3)
    assert set(failures.chembl_id)==c
    prep=staged_table('backup_phase2/preparation_with_attempts.parquet');assert len(prep)==16279
    for row in prep.itertuples():
        raw=row.source_json_utf8.encode('utf-8');assert hashlib.sha256(raw).hexdigest()==row.source_sha256
        assert json.loads(row.attempts_json)==json.loads(raw).get('attempts',[])
    analysis=ROOT/'experiment/docking_analysis'
    audit=json.loads((analysis/'validation.json').read_text(encoding='utf-8'));assert audit['complete']
    for name,value in audit['outputs_sha256'].items():
        path='experiment/docking_analysis/'+name.replace('\\','/')
        assert path in entries and manifest[path]['sha256']==value,path
    figures=collections.Counter(Path(n).suffix.lower() for n in entries if Path(n).suffix.lower() in {'.png','.pdf','.svg'})
    report=dict(phase=2,verified_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),
        staged_SHA256_files_verified=len(manifest),required_files_present=True,ignored_files_staged=0,
        per_file_100MB_limit_passed=True,tree_1GB_limit_passed=True,largest_file=dict(path=largest[0],bytes=largest[1]),
        input_IDs=len(a),successful_IDs=len(b),failed_IDs=len(c),ID_sets_disjoint_and_complete=True,
        failure_IDs=sorted(c),preparation_JSON_roundtrips_verified=len(prep),figures_kept=dict(figures),
        docking_analysis_hashes_verified=len(audit['outputs_sha256']),raw_docking_payloads_staged=0,
        notes=['Final file count/bytes including this report are in size_report.json.',
               'Compression, original-source pose matching and all 146484 RDKit reads are recorded in backup_phase2 package audits.',
               'Original local files are preserved; no docking calculation was rerun.'])
    (ROOT/'backup_audit/phase2_verification.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    print(json.dumps(report,ensure_ascii=False,indent=2))
if __name__=='__main__':main()
