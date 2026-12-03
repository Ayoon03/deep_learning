"""Restore omitted docking inputs, preparation JSON and raw poses from phase 2.

Existing files are verified, never overwritten. Requires pandas/pyarrow.
"""
from pathlib import Path
import gzip,hashlib,json,os
import pandas as pd
ROOT=Path(__file__).resolve().parents[1]
BASE=ROOT/'experiment/docking_full'
PACKAGE=BASE/'backup_phase2'

def sha(path):
    with path.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def install(target,chunks,expected):
    if not target.resolve().is_relative_to(BASE.resolve()):raise ValueError('Destination outside docking directory')
    if target.exists():
        assert sha(target)==expected,f'Existing file differs; refusing replacement: {target}'
        return
    target.parent.mkdir(parents=True,exist_ok=True)
    tmp=target.with_name(target.name+'.restore.tmp')
    with tmp.open('wb') as f:
        for chunk in chunks:f.write(chunk)
    assert sha(tmp)==expected,f'Restored hash mismatch: {target}'
    assert not target.exists(),'Destination appeared during restoration'
    os.replace(tmp,target)
def gunzip_chunks(path):
    with gzip.open(path,'rb') as f:yield from iter(lambda:f.read(4*1024*1024),b'')
def main():
    audit=json.loads((PACKAGE/'package_audit.json').read_text(encoding='utf-8'));assert audit['complete']
    for rel,value in audit['output_sha256'].items():assert sha(BASE/rel)==value,rel
    index=pd.read_parquet(PACKAGE/'prepared_inputs_index.parquet')
    with (PACKAGE/'prepared_inputs.sdf').open('rb') as f:
        for row in index.itertuples():
            f.seek(row.byte_offset);data=f.read(row.bytes)
            assert hashlib.sha256(data).hexdigest()==row.sha256
            install(BASE/row.source,[data],row.sha256)
    prep=pd.read_parquet(PACKAGE/'preparation_with_attempts.parquet')
    for row in prep.itertuples():install(BASE/row.source,[row.source_json_utf8.encode('utf-8')],row.source_sha256)
    comp=json.loads((PACKAGE/'compression_audit.json').read_text(encoding='utf-8'))
    for item in comp['files']:
        assert sha(BASE/item['archive'])==item['gzip_sha256']
        install(BASE/item['source'],gunzip_chunks(BASE/item['archive']),item['original_sha256'])
    def combined():
        for item in comp['files']:yield from gunzip_chunks(BASE/item['archive'])
    complete=json.loads((BASE/'completion_audit.json').read_text(encoding='utf-8'))
    install(BASE/'all_poses.sdf',combined(),complete['outputs_sha256']['all_poses.sdf'])
    comparisons=json.loads((PACKAGE/'attempt_comparison_audit.json').read_text(encoding='utf-8'))
    for item in comparisons['attempts']:
        if item.get('preserved_exception'):
            saved=item['preserved_exception']
            assert sha(BASE/saved['archive'])==saved['gzip_sha256']
            install(BASE/saved['source'],gunzip_chunks(BASE/saved['archive']),saved['original_sha256'])
    print('Restored/verified original inputs, preparation JSON, shard poses, merged poses and nonduplicate attempt evidence. Duplicate attempt copies remain omitted.')

if __name__=='__main__':main()
