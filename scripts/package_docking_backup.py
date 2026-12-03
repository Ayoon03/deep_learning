"""Package completed docking evidence without altering any original data file.

Run with the existing ADMET Python environment (pandas, pyarrow, RDKit).
"""
from pathlib import Path
import collections,datetime,gzip,hashlib,json,os
import pandas as pd
from rdkit import Chem,rdBase

ROOT=Path(__file__).resolve().parents[1]
BASE=ROOT/'experiment/docking_full'
OUT=BASE/'backup_phase2'

def sha(p):
    with Path(p).open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def read(p):return json.loads(Path(p).read_text(encoding='utf-8-sig'))
def write(p,data):
    Path(p).write_text(json.dumps(data,ensure_ascii=False,indent=2,allow_nan=False)+'\n',encoding='utf-8')
def records(path):
    """Yield complete records and report a nonempty interrupted tail separately."""
    with Path(path).open('rb') as f:
        buf=[]
        for line in f:
            buf.append(line)
            if line.strip()==b'$$$$':yield b''.join(buf),True;buf=[]
        tail=b''.join(buf)
        if tail.strip():yield tail,False
def normalized_sha(block):return hashlib.sha256(block.replace(b'\r\n',b'\n')).hexdigest()
def ident(block):return block.lstrip(b'\r\n').splitlines()[0].decode().strip()
def compress(source,dest):
    dest.parent.mkdir(parents=True,exist_ok=True)
    tmp=dest.with_name(dest.name+'.tmp')
    h=hashlib.sha256()
    with source.open('rb') as src,tmp.open('wb') as output:
        with gzip.GzipFile(filename='',mode='wb',fileobj=output,mtime=0,compresslevel=6) as z:
            for chunk in iter(lambda:src.read(4*1024*1024),b''):h.update(chunk);z.write(chunk)
    digest=h.hexdigest()
    with gzip.open(tmp,'rb') as f:assert hashlib.file_digest(f,'sha256').hexdigest()==digest
    assert sha(source)==digest,'Source changed during packaging'
    os.replace(tmp,dest)
    return dict(source=str(source.relative_to(BASE)),archive=str(dest.relative_to(BASE)),
                original_bytes=source.stat().st_size,gzip_bytes=dest.stat().st_size,
                original_sha256=digest,gzip_sha256=sha(dest),decompressed_sha256_verified=True)

def main():
    completed=read(BASE/'completion_audit.json');assert completed['complete']
    for name,value in completed['outputs_sha256'].items():assert sha(BASE/name)==value,name
    summary_audit=read(BASE/'summary_validation.json');assert summary_audit['complete']
    for name,value in summary_audit['outputs_sha256'].items():assert sha(BASE/name)==value,name
    OUT.mkdir(exist_ok=True)
    membership=pd.read_parquet(BASE/'input_membership.parquet')
    results=pd.read_parquet(BASE/'record_results.parquet')
    units=pd.read_parquet(BASE/'unit_results.parquet')
    prep=pd.read_parquet(BASE/'preparation_results.parquet')
    poses=pd.read_parquet(BASE/'all_pose_metrics.parquet')
    failures=pd.read_parquet(BASE/'failed_molecules.parquet')
    ids=set(membership.chembl_id);success=set(results.loc[results.status=='success','chembl_id']);failed=set(results.loc[results.status=='failed','chembl_id'])
    assert membership.chembl_id.is_unique and results.chembl_id.is_unique
    assert set(results.chembl_id)==ids==success|failed and not success&failed
    assert (len(ids),len(success),len(failed))==(16467,16464,3)
    assert set(failures.chembl_id)==failed and len(failures)==3
    assert len(units)==16279 and units.dock_id.is_unique
    assert set(poses.dock_id)==set(units.loc[units.status=='success','dock_id'])
    assert len(poses)==146484 and not poses.duplicated(['dock_id','rank']).any()
    assert set(prep.dock_id)==set(units.dock_id)
    failure_cols=['chembl_id','dock_id','failure_stage','error']
    failures[failure_cols].to_csv(OUT/'failed_IDs_and_reasons.csv',index=False,encoding='utf-8-sig')
    identity=membership[['chembl_id','dock_id']].merge(results[['chembl_id','status','failure_stage','error']],on='chembl_id',validate='one_to_one')
    identity.to_parquet(OUT/'input_ID_reconciliation.parquet',index=False,compression='zstd')
    write(OUT/'input_ID_reconciliation.json',dict(input_IDs=len(ids),successful_IDs=len(success),failed_IDs=len(failed),
        equation='16467 = 16464 + 3',input_equals_success_union_failure=True,success_failure_disjoint=True,
        unique_structures=len(units),successful_structures=int((units.status=='success').sum()),failed_structures=int((units.status=='failed').sum()),
        poses=len(poses),failures=failures[failure_cols].to_dict(orient='records'),
        source_sha256={n:sha(BASE/n) for n in ['input_membership.parquet','record_results.parquet','unit_results.parquet','failed_molecules.parquet','all_pose_metrics.parquet']}))
    print('ID reconciliation: 16467 = 16464 + 3',flush=True)

    # One multi-SDF, source bytes preserved exactly, indexed by immutable dock_id.
    expected_inputs=set(prep.loc[prep.status=='ok','dock_id'])
    input_files=list((BASE/'inputs').glob('*.sdf'))
    assert len(input_files)==16276 and {p.stem for p in input_files}==expected_inputs
    prep_lookup=prep.set_index('dock_id')
    input_index=[];offset=0
    with (OUT/'prepared_inputs.sdf').open('wb') as output:
        for dock_id in units.dock_id:
            if dock_id not in expected_inputs:continue
            p=BASE/'inputs'/f'{dock_id}.sdf';data=p.read_bytes();rr=list(records(p))
            assert len(rr)==1 and rr[0][1] and ident(rr[0][0])==dock_id and data.endswith(b'\n')
            digest=hashlib.sha256(data).hexdigest();assert digest==prep_lookup.loc[dock_id,'sdf_sha256']
            output.write(data)
            input_index.append(dict(dock_id=dock_id,record_index=len(input_index),byte_offset=offset,bytes=len(data),sha256=digest,source=f'inputs/{dock_id}.sdf'))
            offset+=len(data)
    index=pd.DataFrame(input_index);index.to_parquet(OUT/'prepared_inputs_index.parquet',index=False,compression='zstd')
    with (OUT/'prepared_inputs.sdf').open('rb') as f:
        for row in input_index:
            assert f.tell()==row['byte_offset']
            data=f.read(row['bytes']);assert hashlib.sha256(data).hexdigest()==row['sha256'] and ident(data)==row['dock_id']
        assert not f.read(1)
    print('Prepared multi-SDF: 16276 exact input records',flush=True)

    # JSON text columns are explicit: lossless variable-schema attempts history,
    # plus the original complete JSON text for byte-exact source reconstruction.
    json_files=sorted((BASE/'preparation').glob('*.json'));assert len(json_files)==16279
    prep_rows=[]
    for p in json_files:
        raw=p.read_bytes();obj=json.loads(raw);assert obj['dock_id']==p.stem
        flat={k:v for k,v in obj.items() if k!='attempts'}
        flat.update(attempts_json=json.dumps(obj.get('attempts',[]),ensure_ascii=False,sort_keys=True),
            source_json_utf8=raw.decode('utf-8'),source_sha256=hashlib.sha256(raw).hexdigest(),source=f'preparation/{p.name}')
        prep_rows.append(flat)
    fullprep=pd.DataFrame(prep_rows);assert set(fullprep.dock_id)==set(units.dock_id)
    fullprep.to_parquet(OUT/'preparation_with_attempts.parquet',index=False,compression='zstd')
    restored=pd.read_parquet(OUT/'preparation_with_attempts.parquet')
    for row in restored.itertuples():
        raw=row.source_json_utf8.encode('utf-8');obj=json.loads(raw)
        assert hashlib.sha256(raw).hexdigest()==row.source_sha256
        assert json.loads(row.attempts_json)==obj.get('attempts',[])
        assert obj['dock_id']==row.dock_id
    print('Preparation: 16279 lossless JSON records, including attempts',flush=True)

    compression=[];attempt_comparison=[];source_checks=[];all_counter=collections.Counter()
    all_shard_hash=hashlib.sha256();rdkit_count=0
    folders=sorted((BASE/'shards').glob('shard-*'));assert len(folders)==33
    for folder in folders:
        audit=read(folder/'completion.json')
        for name,value in audit['files'].items():assert sha(folder/name)==value,str(folder/name)
        source=folder/'poses.sdf'
        metrics=pd.read_parquet(folder/'pose_metrics.parquet');recs=list(records(source))
        assert len(recs)==len(metrics)==audit['poses'] and all(ok for _,ok in recs)
        counter=collections.Counter();needed=collections.defaultdict(dict)
        for (block,_),row in zip(recs,metrics.itertuples()):
            assert ident(block)==row.dock_id
            digest=normalized_sha(block);counter[digest]+=1;all_counter[digest]+=1
            key=row.original_pose_file.replace('\\','/')
            needed[key][int(row.original_record_index)]=(digest,row.dock_id)
        for original,indices in needed.items():
            found=0
            for i,(block,complete) in enumerate(records(BASE/original)):
                if i in indices:
                    assert complete and (normalized_sha(block),ident(block))==indices[i],(original,i)
                    found+=1
            assert found==len(indices)
            source_checks.append(dict(shard=folder.name,original_file=original,selected_records_verified=found))
        with source.open('rb') as f:
            for chunk in iter(lambda:f.read(4*1024*1024),b''):all_shard_hash.update(chunk)
        item=compress(source,folder/'poses.sdf.gz')
        # Verify every compressed record can be read by the documented RDKit API.
        count=0
        with gzip.open(folder/'poses.sdf.gz','rb') as f,rdBase.BlockLogs():
            for mol in Chem.ForwardSDMolSupplier(f,sanitize=False,removeHs=False):
                assert mol is not None and mol.GetNumConformers()==1
                assert mol.GetProp('_Name')==metrics.iloc[count].dock_id
                count+=1
        assert count==len(metrics);rdkit_count+=count;item['RDKit_records_verified']=count;compression.append(item)
        for attempt in sorted(folder.glob('attempt-*/poses.sdf')):
            remaining=counter.copy();matched=0;unmatched=0;tail=0
            for block,complete in records(attempt):
                if not complete:tail+=len(block);continue
                digest=normalized_sha(block)
                if remaining[digest]:remaining[digest]-=1;matched+=1
                else:unmatched+=1
            entry=dict(source=str(attempt.relative_to(BASE)),sha256=sha(attempt),bytes=attempt.stat().st_size,
                matched_final_records=matched,unmatched_complete_records=unmatched,trailing_fragment_bytes=tail,
                comparison='Exact SDF record bytes after CRLF-to-LF normalization; multiplicity respected',
                duplicate_content_only=(unmatched==0 and tail==0))
            if unmatched or tail:
                dest=OUT/'attempt_exceptions'/f'{folder.name}__{attempt.parent.name}.sdf.gz'
                entry['preserved_exception']=compress(attempt,dest)
            attempt_comparison.append(entry)
        print(f'{folder.name}: {count} poses, {item["original_bytes"]} -> {item["gzip_bytes"]} bytes',flush=True)
    assert all_shard_hash.hexdigest()==completed['outputs_sha256']['all_poses.sdf']
    assert rdkit_count==len(poses)
    write(OUT/'attempt_comparison_audit.json',dict(all_final_poses_match_original_source=True,
        selected_source_records=sum(r['selected_records_verified'] for r in source_checks),source_mapping=source_checks,
        attempts=attempt_comparison,nonidentical_attempts_preserved=sum(not a['duplicate_content_only'] for a in attempt_comparison),
        all_poses_sdf_is_exact_shard_concatenation=True,all_poses_sha256=all_shard_hash.hexdigest(),
        originals_deleted=False))
    original=sum(r['original_bytes'] for r in compression);compressed=sum(r['gzip_bytes'] for r in compression)
    write(OUT/'compression_audit.json',dict(algorithm='gzip',level=6,mtime=0,shards=len(compression),original_bytes=original,
        gzip_bytes=compressed,compression_ratio=original/compressed,poses=rdkit_count,all_gzip_roundtrip_sha256_match=True,
        all_gzip_records_read_by_RDKit=True,files=compression))
    outputs=[p for p in OUT.rglob('*') if p.is_file() and p.name!='package_audit.json']
    write(OUT/'package_audit.json',dict(complete=True,created_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),
        input_records=16276,preparation_records=16279,attempts_history_lossless=True,all_original_files_preserved=True,
        input_multi_sdf_sha256=sha(OUT/'prepared_inputs.sdf'),original_preparation_fields_preserved_in='source_json_utf8',
        output_sha256={str(p.relative_to(BASE)):sha(p) for p in outputs},
        immutable_source_audits={n:sha(BASE/n) for n in ['completion_audit.json','summary_validation.json']}))
    print(json.dumps(dict(original_pose_bytes=original,gzip_pose_bytes=compressed,compression_ratio=original/compressed,
        attempt_exception_files=sum(not a['duplicate_content_only'] for a in attempt_comparison)),indent=2),flush=True)

if __name__=='__main__':main()
