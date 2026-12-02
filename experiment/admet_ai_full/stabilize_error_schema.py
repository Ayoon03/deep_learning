"""Audited, non-numerical checkpoint migration after the benchmark exits."""
import copy,msvcrt,shutil
from common import *

def main():
    lock=(BASE/'run.lock').open('a+b');lock.seek(0)
    msvcrt.locking(lock.fileno(),msvcrt.LK_NBLCK,1)
    state=read(BASE/'checkpoint.json')
    assert state['completed_rows']==50000 and len(state['batches'])==1
    assert not (BASE/'schema_compatibility_migration.json').exists()
    old_signature=copy.deepcopy(state['signature'])
    path=BASE/'run_full.py'
    assert sha(path)==old_signature['code_sha256']['run_full.py']
    before=path.read_text(encoding='utf-8')
    old="result['admet_error']=result.model_smiles.map(errors).fillna('')"
    new="result['admet_error']=result.model_smiles.map(errors).astype('object').fillna('')"
    assert before.count(old)==1
    archive=BASE/'benchmark_code';archive.mkdir(exist_ok=True)
    shutil.copyfile(path,archive/'run_full.py')
    shutil.copyfile(BASE/'common.py',archive/'common.py')
    shutil.copyfile(BASE/'runtime.json',archive/'runtime.json')
    for item in state['batches']:assert sha(BASE/'batches'/item['file'])==item['sha256']
    path.write_text(before.replace(old,new),encoding='utf-8')
    new_signature=copy.deepcopy(old_signature)
    new_signature['code_sha256']['run_full.py']=sha(path)
    migration=dict(created_utc=utc(),reason='Pandas maps an empty error dictionary to float/object but nonempty dictionaries to StringDtype. Explicit object dtype preserves a stable Arrow string error column when failure rows appear.',
        old_signature=old_signature,new_signature=new_signature,only_code_change=dict(before=old,after=new),
        numerical_prediction_or_percentile_changes=False,reused_verified_rows=50000,
        first_batch_bytes_and_SHA256_unchanged=True,first_batch_producer_signature=old_signature,
        benchmark_archive='benchmark_code',failure_fixture='verification/failure_schema_audit.json')
    write(BASE/'schema_compatibility_migration.json',migration)
    state['signature']=new_signature
    state['compatible_migrations']=[dict(file='schema_compatibility_migration.json',sha256=sha(BASE/'schema_compatibility_migration.json'))]
    state['batches'][0]['producer_signature']=old_signature
    write(BASE/'checkpoint.json',state)
    lock.close()
    print('Error schema stabilized; first 50000 predictions unchanged')

if __name__=='__main__':main()
