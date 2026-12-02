"""Re-predict official 2579-drug identities with the same 2.0.1 candidate model."""
import os
for name in ['OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','NUMEXPR_NUM_THREADS','POLARS_MAX_THREADS']:os.environ[name]='4'
from common import *
import time,contextlib,io,gc

def main():
    limits=apply_cpu_and_ram_limits()
    import numpy as np
    import pandas as pd
    import torch
    from admet_ai import ADMETModel
    from run_full import Monitor
    torch.set_num_threads(4);torch.set_num_interop_threads(1)
    assert torch.cuda.is_available()
    torch.cuda.set_per_process_memory_fraction(3*GIB/torch.cuda.get_device_properties(0).total_memory)
    original=BASE/'reference/drugbank_approved_v1_3_1.csv'
    ref=pd.read_csv(original);assert len(ref)==2579 and ref.id.is_unique
    endpoints=[r['endpoint'] for r in read(OLD/'endpoint_directions.json')]
    unique=ref.smiles.drop_duplicates().tolist()
    model=ADMETModel(num_workers=0,drugbank_path=None);assert model.device=='cuda'
    parts=[];start=time.perf_counter()
    with Monitor() as monitor:
        for i in range(0,len(unique),256):
            smiles=unique[i:i+256];path=BASE/'reference'/f'repredicted-{i//256:03d}.parquet'
            if path.exists():pred=pd.read_parquet(path).set_index('smiles')
            else:
                with contextlib.redirect_stdout(io.StringIO()),contextlib.redirect_stderr(io.StringIO()):pred=model.predict(smiles=smiles)
                torch.cuda.synchronize()
                assert pred.index.tolist()==smiles and np.isfinite(pred.to_numpy()).all()
                pred.index.name='smiles';pred.reset_index().to_parquet(path,index=False,compression='zstd')
            parts.append(pred);gc.collect()
            print('REFERENCE',min(i+256,len(unique)),'/',len(unique),'RSS_GiB',round(monitor.sample()/GIB,2),flush=True)
        preds=pd.concat(parts)
        assert preds.index.tolist()==unique and np.isfinite(preds[endpoints].to_numpy()).all()
        selected=ref.iloc[:,:8].merge(preds[endpoints],left_on='smiles',right_index=True,how='left',validate='many_to_one',sort=False)
        assert len(selected)==2579 and selected.id.tolist()==ref.id.tolist()
        assert np.isfinite(selected[endpoints].to_numpy()).all()
        selected.to_csv(SELECTED_REFERENCE,index=False,float_format='%.17g')
        assert monitor.peak<4*GIB
        write(BASE/'reference/reference_reprediction_audit.json',dict(source=read(BASE/'reference/reference_download.json'),
            original_rows=2579,unique_structures=len(unique),reference_ID_order_preserved=True,
            ADMET_AI_version='2.0.1',GPU=torch.cuda.get_device_name(0),limits=limits,
            outputs=52,missing_values=0,old_model_predictions_used=False,original_SMILES_used_without_additional_standardization=True,
            peak_process_tree_RSS_bytes=monitor.peak,seconds=time.perf_counter()-start,
            output_sha256=sha(SELECTED_REFERENCE),completed_utc=utc()))
        print('REFERENCE_COMPLETE',time.perf_counter()-start,flush=True)

if __name__=='__main__':main()
