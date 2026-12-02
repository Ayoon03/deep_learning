"""Verify real cohort accounting and benchmark output before the long run."""
from common import *
from dock_tools import parse_output
import pandas as pd,numpy as np

def main():
    m=read(BASE/'input_manifest.json');units=pd.read_parquet(BASE/'docking_units.parquet')
    members=pd.read_parquet(BASE/'input_membership.parquet');sample=pd.read_parquet(BASE/'benchmark/sample_100.parquet')
    assert members.chembl_id.is_unique and units.dock_id.is_unique
    assert len(members)==16467 and len(units)==16279
    assert members.in_primary.sum()==14322 and members.in_similarity_control.sum()==5000
    assert (members.in_primary & members.in_similarity_control).sum()==2855
    assert set(members.dock_id)==set(units.dock_id)
    assert units.alias_count.sum()==len(members)
    assert members.dock_id.value_counts().sort_index().equals(units.set_index('dock_id').alias_count.sort_index())
    assert units.shard.tolist()==(np.arange(len(units))//500).tolist()
    assert set(sample.dock_id)<=set(units.dock_id) and len(sample)==100
    results=[]
    for mode in MODES:
        folder=BASE/'benchmark'/mode['name']
        if not (folder/'run.json').exists():continue
        run=read(folder/'run.json');assert run['exit_code']==0
        groups,errors=parse_output(folder/'poses.sdf',sample.dock_id,mode['cnn']);assert len(groups)==100 and not errors
        # Top-1 must correspond to the requested GNINA ordering, not lowest energy substituted later.
        for rows in groups.values():
            values=[p['affinity'] if mode['cnn']=='none' else -p['CNNscore'] for p in rows]
            assert all(a<=b+1e-6 for a,b in zip(values,values[1:]))
        outcomes=pd.DataFrame([dict(dock_id=i,status='success',num_poses=len(rows),
            **{k:rows[0][k] for k in ['affinity','CNNscore','CNNaffinity']}) for i,rows in groups.items()])
        joined=units.merge(outcomes,on='dock_id',validate='one_to_one',how='left')
        aliases=members.merge(joined[['dock_id','status','num_poses','affinity','CNNscore','CNNaffinity']],on='dock_id',validate='many_to_one',how='left')
        assert len(joined)==len(units) and len(aliases)==len(members)
        assert set(aliases.loc[aliases.status.notna(),'dock_id'])==set(groups)
        results.append(dict(mode=mode['name'],valid_ligands=len(groups),valid_poses=sum(map(len,groups.values())),rank_order_verified=True,alias_join_verified=True))
    assert len(results)>=2
    write(BASE/'preflight_validation.json',dict(complete=True,ID_accounting_verified=True,shard_boundaries_verified=True,
        benchmark_results=results,updated_utc=utc()))
    print(json.dumps(results),flush=True)

if __name__=='__main__':main()
