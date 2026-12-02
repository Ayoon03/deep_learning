"""Exact main + similarity-only control cohorts; no ADMET selection."""
from common import *
import numpy as np,pandas as pd,polars as pl
from rdkit import Chem,rdBase
from rdkit.Chem import Lipinski,Descriptors

def main():
    for folder in ['inputs','preparation','benchmark','shards','logs','figures']:(BASE/folder).mkdir(parents=True,exist_ok=True)
    columns=['source_row_number','chembl_id','canonical_smiles','model_smiles','jh2_mixed_classifier_score','max_tanimoto_jh2_447']
    main=pd.read_parquet(PRIMARY,columns=columns);assert len(main)==14322 and main.chembl_id.is_unique
    assert main.jh2_mixed_classifier_score.ge(.1).all()
    control=(pl.scan_parquet(LIBRARY).sort(['max_tanimoto_jh2_447','source_row_number','chembl_id'],descending=[True,False,False])
        .head(5000).select(columns).collect().to_pandas())
    control['similarity_rank']=np.arange(1,5001)
    control.to_parquet(BASE/'similarity_control_5000.parquet',index=False,compression='zstd')
    frame=pd.concat([main,control],ignore_index=True).drop_duplicates('chembl_id',keep='first').sort_values('source_row_number').reset_index(drop=True)
    frame['in_primary']=frame.chembl_id.isin(main.chembl_id)
    frame['in_similarity_control']=frame.chembl_id.isin(control.chembl_id)
    frame['similarity_rank']=frame.chembl_id.map(control.set_index('chembl_id').similarity_rank).astype('Int64')
    frame['dock_id']=frame.model_smiles.map(lambda s:'LIG_'+hashlib.sha256(s.encode()).hexdigest()[:20])
    units=frame.drop_duplicates('dock_id').copy().reset_index(drop=True)
    assert units.dock_id.nunique()==units.model_smiles.nunique()
    annotation=[]
    for row in units.itertuples():
        mol=Chem.MolFromSmiles(row.model_smiles)
        annotation.append(dict(dock_id=row.dock_id,heavy_atoms=mol.GetNumHeavyAtoms() if mol else None,
            rotatable_bonds=Lipinski.NumRotatableBonds(mol) if mol else None,
            molecular_weight=Descriptors.MolWt(mol) if mol else None,
            formal_charge=Chem.GetFormalCharge(mol) if mol else None))
    units=units.merge(pd.DataFrame(annotation),on='dock_id',validate='one_to_one',how='left')
    membership=frame.groupby('dock_id').agg(in_primary=('in_primary','any'),in_similarity_control=('in_similarity_control','any'),alias_count=('chembl_id','size'))
    units=units.drop(columns=['in_primary','in_similarity_control']).merge(membership,on='dock_id',validate='one_to_one')
    units['unit_index']=np.arange(len(units));units['shard']=units.unit_index//SHARD_SIZE
    frame=frame.merge(units[['dock_id','chembl_id','alias_count','shard']].rename(columns={'chembl_id':'representative_chembl_id'}),on='dock_id',validate='many_to_one',how='left')
    frame['duplicate_structure_alias']=frame.chembl_id.ne(frame.representative_chembl_id)
    frame.to_parquet(BASE/'input_membership.parquet',index=False,compression='zstd')
    units.to_parquet(BASE/'docking_units.parquet',index=False,compression='zstd')
    frame[frame.duplicate_structure_alias| (frame.in_primary&frame.in_similarity_control)].to_csv(BASE/'overlap_and_aliases.tsv',sep='\t',index=False,encoding='utf-8-sig')
    order=np.random.default_rng(SEED).permutation(len(units))
    units.iloc[order].to_parquet(BASE/'benchmark_sampling_order.parquet',index=False,compression='zstd')
    box=read(BOX)
    (BASE/'inputs/gnina_box.txt').write_text('\n'.join(f'{field}_{axis} = {v}' for field in ['center','size'] for axis,v in zip('xyz',box[field]))+'\n',encoding='ascii')
    manifest=dict(created_utc=utc(),primary_IDs=14322,control_IDs=5000,ID_overlap=len(set(main.chembl_id)&set(control.chembl_id)),
        union_IDs=len(frame),unique_docking_structures=len(units),duplicate_structure_alias_IDs=int(frame.duplicate_structure_alias.sum()),
        primary_unique_structures=int(units.in_primary.sum()),control_unique_structures=int(units.in_similarity_control.sum()),
        control_cutoff_tanimoto=float(control.max_tanimoto_jh2_447.min()),control_selection='Top 5000 of the full 2501912 Ro5 universe by max_tanimoto_jh2_447 descending; source_row_number then chembl_id break ties. No activity or ADMET filtering.',
        deduplication='Exact existing model_smiles, preserving defined stereochemistry and formal charge; no new tautomer/protonation enumeration',
        RDKit=rdBase.rdkitVersion,seed=SEED,CPU=CPU,num_modes=9,scoring='vina',image=IMAGE,image_id=IMAGE_ID,
        sources={str(p.relative_to(EXP)):sha(p) for p in [PRIMARY,LIBRARY,RECEPTOR,BOX]},
        membership_sha256=sha(BASE/'input_membership.parquet'),units_sha256=sha(BASE/'docking_units.parquet'),
        box=box,full_docking_authorized=True,selection_time_limit_seconds=3*86400,
        benchmark_sample='Fixed-seed uniform random order over unique input structures; first 100 successfully prepared structures. Preparation failures retained and replacements recorded.')
    assert manifest['sources'][str(RECEPTOR.relative_to(EXP))]=='046da53b75e996b11b29f772b04717d952d2bb19e5d6e3f0fa0dc02591a0341c'
    write(BASE/'input_manifest.json',manifest)
    print(json.dumps({k:v for k,v in manifest.items() if k not in ['sources','box']},ensure_ascii=False),flush=True)

if __name__=='__main__':main()
