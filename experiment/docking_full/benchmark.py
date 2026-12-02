"""100 ligands in one GNINA invocation per condition, excluding Docker startup."""
from common import *
from dock_tools import *
import pandas as pd

def main():
    ensure_container()
    sample=pd.read_parquet(BASE/'benchmark/sample_100.parquet');assert len(sample)==100 and sample.dock_id.is_unique
    path=BASE/'benchmark/input_100.sdf';assert len(list(sdf_records(path)))==100
    manifest=read(BASE/'input_manifest.json');N=manifest['unique_docking_structures']
    results=[]
    for mode in MODES:
        folder=BASE/'benchmark'/mode['name']
        print('BENCHMARK_START',mode['name'],flush=True)
        run=run_job(folder,path,mode,100,timeout=7200)
        groups,bad=parse_output(folder/'poses.sdf',sample.dock_id,mode['cnn'],exit_code=run['exit_code'])
        seconds_per_input=run['gnina_seconds']/100
        # Estimated full work includes all unique structures, even later preparation failures.
        projected=seconds_per_input*N
        row=dict(**mode,gnina_seconds=run['gnina_seconds'],seconds_per_molecule=seconds_per_input,
            successful_ligands=len(groups),failed_or_missing_ligands=100-len(groups),output_poses=sum(len(v) for v in groups.values()),
            exit_code=run['exit_code'],timed_out=run['timed_out'],projected_total_seconds=projected,
            projected_total_days=projected/86400,within_3_days=projected<=3*86400 and run['exit_code']==0 and len(groups)==100,
            input_sha256=sha(path),output_sha256=sha(folder/'poses.sdf') if (folder/'poses.sdf').exists() else None)
        records=[{k:v for k,v in p.items() if k!='block'} for group in groups.values() for p in group]
        pd.DataFrame(records).to_parquet(folder/'pose_metrics.parquet',index=False,compression='zstd')
        write(folder/'evaluation.json',dict(result=row,errors=bad,missing_ids=sorted(set(sample.dock_id)-set(groups))))
        results.append(row);write(BASE/'benchmark/results.json',results)
        print('BENCHMARK_RESULT',json.dumps(row),flush=True)
    pd.DataFrame(results).to_csv(BASE/'benchmark/results.tsv',sep='\t',index=False,encoding='utf-8-sig')
    eligible=[r for r in reversed(results) if r['within_3_days']]
    selected=eligible[0] if eligible else None
    selection=dict(selected=selected,full_execution_allowed=selected is not None,unique_structures=N,
        rule='Highest priority within 3 projected days: rescore e16 > rescore e8 > none e8',
        no_mode_under_limit=selected is None,created_utc=utc(),
        timing_excludes='Docker creation/startup and docker exec roundtrip; GNINA initialization is amortized once across 100 molecules',
        caveats='Single fixed-seed sample; size/flexibility tails and retries can change full-run time. Preparation time and final summaries are separate.',
        benchmark_sample_sha256=sha(BASE/'benchmark/sample_100.parquet'),benchmark_input_sha256=sha(path))
    write(BASE/'mode_selection.json',selection)
    print('MODE_SELECTION',json.dumps(selection),flush=True)

if __name__=='__main__':main()
