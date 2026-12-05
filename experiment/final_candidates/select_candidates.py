"""User-authorized two-track selection from existing GNINA poses; no docking/filter reruns."""
from pathlib import Path
import datetime, hashlib, json, platform, re
import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist
from rdkit import Chem, DataStructs, rdBase
from rdkit.Chem import rdFingerprintGenerator

BASE = Path(__file__).resolve().parent
EXP = BASE.parent
ANALYSIS = EXP / 'docking_analysis'
DOCK = EXP / 'docking_full'
RECEPTOR = EXP / 'receptor/8S9A_A_receptor.pdb'
ENDPOINTS = ['hERG','DILI','AMES','ClinTox','Caco2_Wang','HIA_Hou',
             'Bioavailability_Ma','Pgp_Broccatelli','CYP3A4_Veith','CYP2D6_Veith','Solubility_AqSolDB']

def sha(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as f:
        for b in iter(lambda:f.read(4*1024*1024),b''): h.update(b)
    return h.hexdigest()

def write_json(name,data):
    (BASE/name).write_text(json.dumps(data,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')

def save(df,name):
    df.to_csv(BASE/(name+'.csv'),index=False,encoding='utf-8-sig')
    df.to_parquet(BASE/(name+'.parquet'),index=False,compression='zstd')

def sdf_records(path):
    buf=[]
    with path.open(encoding='utf-8') as f:
        for line in f:
            buf.append(line)
            if line.strip()=='$$$$':
                yield ''.join(buf)
                buf=[]

def receptor_atoms():
    atoms=[]
    for line in RECEPTOR.read_text().splitlines():
        if line[:6].strip()!='ATOM': continue
        element=line[76:78].strip()
        if element in ['H','D']: continue
        if line[16] not in [' ','A']: continue
        atoms.append(dict(serial=int(line[6:11]),atom_name=line[12:16].strip(),
            residue_name=line[17:20].strip(),chain=line[21],residue_number=int(line[22:26]),
            insertion_code=line[26].strip(),element=element,x=float(line[30:38]),
            y=float(line[38:46]),z=float(line[46:54]),pdb_line=line))
    frame=pd.DataFrame(atoms)
    frame['residue_id']=[f"{r.chain}:{r.residue_name}{r.residue_number}{r.insertion_code}" for r in frame.itertuples()]
    assert len(frame)>2000 and not frame.duplicated(['chain','residue_number','insertion_code','atom_name']).any()
    return frame

def main():
    for folder in ['poses','pockets','structures','figures','assets']:
        (BASE/folder).mkdir(parents=True,exist_ok=True)
    sources=[ANALYSIS/'selected_poses_0p8.parquet',ANALYSIS/'top200/top200_CNNscore_ge_0p8.parquet',
             DOCK/'all_pose_metrics.parquet',RECEPTOR,EXP/'activity_model/full_ro5_screen/similarity_references.json']
    source_hashes={str(p.relative_to(EXP)):sha(p) for p in sources}
    selected=pd.read_parquet(sources[0]).sort_values(['affinity','chembl_id','dock_id'],kind='stable')
    pools={'A':selected[selected.cohort=='both'], 'B':selected[selected.max_tanimoto_jh2_447<.4]}
    top=pd.read_parquet(sources[1]).set_index('dock_id')
    groups=[]
    for track,pool in pools.items():
        chosen=pool.head(10)
        assert len(chosen)==10 and set(chosen.dock_id)<=set(top.index)
        rows=top.loc[chosen.dock_id].reset_index().copy()
        assert np.allclose(rows.affinity,chosen.affinity,rtol=0,atol=1e-10)
        rows['selection_track']=track
        rows['track_rank']=np.arange(1,11)
        rows['candidate_label']=[f'{track}{i:02d}' for i in range(1,11)]
        rows['selected_by_user_rule']=True
        rows=rows.drop(columns='analysis_only_not_final_candidate')
        groups.append(rows)
    result=pd.concat(groups,ignore_index=True)
    assert len(result)==20 and result.dock_id.is_unique
    assert (result.CNNscore>=.8).all()
    assert (result.loc[result.selection_track=='A','membership_group']=='both').all()
    assert (result.loc[result.selection_track=='B','max_tanimoto_jh2_447']<.4).all()
    # Independently re-check the best eligible pose against all nine stored poses.
    allposes=pd.read_parquet(sources[2])
    best=allposes[allposes.CNNscore>=.8].sort_values(['dock_id','affinity','rank']).drop_duplicates('dock_id').set_index('dock_id')
    assert (best.loc[result.dock_id,'rank'].to_numpy()==result.selected_pose_rank_in_original_CNN_order.to_numpy()).all()
    references=pd.DataFrame(json.loads(sources[4].read_text(encoding='utf-8')))
    references=references[references.domain=='JH2'].reset_index(drop=True)
    assert len(references)==447
    gen=rdFingerprintGenerator.GetMorganGenerator(radius=2,fpSize=2048,includeChirality=True)
    fps=[gen.GetFingerprint(Chem.MolFromSmiles(s)) for s in references.model_smiles]
    ref_matches=[]
    for r in result.itertuples():
        vals=np.asarray(DataStructs.BulkTanimotoSimilarity(gen.GetFingerprint(Chem.MolFromSmiles(r.model_smiles)),fps))
        maximum=float(vals.max())
        assert abs(maximum-r.max_tanimoto_jh2_447)<1e-7
        hits=references.loc[np.isclose(vals,maximum,rtol=0,atol=1e-12)]
        ref_matches.append(dict(dock_id=r.dock_id,max_tanimoto_recomputed=maximum,
            nearest_JH2_bindingdb_monomer_ids=';'.join(hits.monomer_ids.astype(str)),
            nearest_JH2_reference_smiles=hits.model_smiles.iloc[0],nearest_JH2_reference_ties=len(hits)))
    result=result.merge(pd.DataFrame(ref_matches),on='dock_id',validate='one_to_one')
    protein=receptor_atoms()
    xyz=protein[['x','y','z']].to_numpy()
    blocks={}
    for filename,rows in result.groupby('pose_file'):
        path=DOCK/filename
        source_hashes[str(path.relative_to(EXP))]=sha(path)
        desired={int(r.sdf_record_index):r for r in rows.itertuples()}
        for idx,block in enumerate(sdf_records(path)):
            if idx in desired:
                row=desired[idx]
                assert block.splitlines()[0].strip()==row.dock_id
                props={m.group(1).strip():m.group(2).strip() for m in re.finditer(r'>\s*<([^>]+)>[^\n]*\n([^\n]*)',block)}
                for field,prop in [('affinity','minimizedAffinity'),('CNNscore','CNNscore'),('CNNaffinity','CNNaffinity')]:
                    assert abs(float(props[prop])-getattr(row,field))<1e-8
                blocks[row.dock_id]=block
            if idx>=max(desired): break
    assert len(blocks)==20
    contact_rows=[];pair_rows=[];pose_checks=[];viewer=[]
    for row in result.itertuples():
        block=blocks[row.dock_id]
        with rdBase.BlockLogs(): mol=Chem.MolFromMolBlock(block,sanitize=False,removeHs=False)
        assert mol is not None
        conf=mol.GetConformer()
        coords=conf.GetPositions()
        heavy=[a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum()>1]
        assert len(heavy)==row.heavy_atoms and np.isfinite(coords).all()
        distances=cdist(coords[heavy],xyz)
        prefix=f'{row.candidate_label}_{row.chembl_id}'
        # Preserve original record and coordinates byte-for-byte (apart from newline encoding).
        (BASE/'poses'/f'{prefix}.sdf').write_text(block,encoding='utf-8')
        pocket_residues=[];localcontacts=[]
        for residue_id,ix in protein.groupby('residue_id',sort=False).groups.items():
            ix=np.asarray(list(ix));d=distances[:,ix]
            if d.min()>5.0: continue
            li,ri=np.unravel_index(d.argmin(),d.shape)
            pa=protein.loc[ix[ri]];lai=int(heavy[li])
            record=dict(candidate_label=row.candidate_label,chembl_id=row.chembl_id,dock_id=row.dock_id,
                selection_track=row.selection_track,residue_id=residue_id,
                residue_name=pa.residue_name,chain=pa.chain,residue_number=int(pa.residue_number),
                insertion_code=pa.insertion_code,min_distance_A=float(d.min()),
                closest_ligand_atom_index_1based=lai+1,closest_ligand_element=mol.GetAtomWithIdx(lai).GetSymbol(),
                closest_receptor_atom=pa.atom_name,closest_receptor_atom_serial=int(pa.serial),
                heavy_atom_pairs_within_5A=int((d<=5).sum()),contact_definition='heavy-atom distance <= 5.0 A; not a typed chemical interaction')
            contact_rows.append(record);localcontacts.append(record);pocket_residues.append(residue_id)
            for lpi,rpi in zip(*np.where(d<=5.0)):
                ai=int(heavy[lpi]);receptor_atom=protein.loc[ix[rpi]]
                pair_rows.append(dict(candidate_label=row.candidate_label,chembl_id=row.chembl_id,residue_id=residue_id,
                    ligand_atom_index_1based=ai+1,ligand_element=mol.GetAtomWithIdx(ai).GetSymbol(),
                    receptor_atom_serial=int(receptor_atom.serial),receptor_atom_name=receptor_atom.atom_name,
                    receptor_element=receptor_atom.element,distance_A=float(d[lpi,rpi])))
        pocket=protein[protein.residue_id.isin(pocket_residues)]
        pocket_pdb='\n'.join(pocket.pdb_line)+'\nTER\nEND\n'
        (BASE/'pockets'/f'{prefix}_5A_residues.pdb').write_text(pocket_pdb,encoding='utf-8')
        localcontacts.sort(key=lambda x:x['min_distance_A'])
        pd.DataFrame(localcontacts).to_csv(BASE/'pockets'/f'{prefix}_contacts.csv',index=False,encoding='utf-8-sig')
        pose_checks.append(dict(candidate_label=row.candidate_label,dock_id=row.dock_id,
            heavy_atom_count=len(heavy),n_contact_residues=len(localcontacts),
            min_receptor_heavy_atom_distance_A=float(distances.min()),
            source_pose_sha256=hashlib.sha256(block.encode()).hexdigest(),
            scores_match_source=True,coordinates_unmodified=True))
        viewer.append(dict(label=row.candidate_label,chembl_id=row.chembl_id,
            title=f'{row.candidate_label} | {row.chembl_id}',sdf=block,pocket_pdb=pocket_pdb,
            scores=dict(affinity=row.affinity,CNNscore=row.CNNscore,CNNaffinity=row.CNNaffinity),
            contacts=[dict(residue_id=c['residue_id'],chain=c['chain'],resi=c['residue_number'],
                resn=c['residue_name'],distance=c['min_distance_A'],
                ligand_xyz=coords[c['closest_ligand_atom_index_1based']-1].tolist(),
                receptor_xyz=protein.loc[protein.serial==c['closest_receptor_atom_serial'],['x','y','z']].iloc[0].tolist()) for c in localcontacts]))
    contacts=pd.DataFrame(contact_rows).sort_values(['candidate_label','min_distance_A'])
    pairs=pd.DataFrame(pair_rows).sort_values(['candidate_label','distance_A'])
    save(contacts,'residue_contacts_5A');save(pairs,'atom_pairs_5A')
    details=pd.DataFrame(pose_checks)
    result=result.merge(details[['dock_id','n_contact_residues','min_receptor_heavy_atom_distance_A']],on='dock_id',validate='one_to_one')
    first=['candidate_label','selection_track','track_rank','chembl_id','all_chembl_ids','dock_id',
           'affinity','CNNscore','CNNaffinity','membership_group','max_tanimoto_jh2_447',
           'pred_logS_professor_log10_mol_L']
    percentiles=[c+'_drugbank_approved_percentile' for c in ENDPOINTS]
    result=result[first+percentiles+[c for c in result if c not in first+percentiles]]
    for track,name in [('A','A_score_priority_top10'),('B','B_novelty_priority_top10')]:
        part=result[result.selection_track==track]
        save(part,name)
        (BASE/'poses'/f'{track}_selected_10_poses.sdf').write_text(''.join(blocks[k] for k in part.dock_id),encoding='utf-8')
    save(result,'all_20_candidates')
    (BASE/'poses/all_20_selected_poses.sdf').write_text(''.join(blocks[k] for k in result.dock_id),encoding='utf-8')
    save(details,'pose_validation')
    freq=contacts.groupby(['chain','residue_number','residue_name','residue_id']).agg(
        candidates=('candidate_label','nunique'),minimum_distance_A=('min_distance_A','min'),
        median_min_distance_A=('min_distance_A','median')).reset_index().sort_values(['candidates','residue_number'],ascending=[False,True])
    save(freq,'residue_contact_frequency')
    write_json('viewer_data.json',viewer)
    required=['affinity','CNNscore','CNNaffinity','max_tanimoto_jh2_447','pred_logS_professor_log10_mol_L']+percentiles
    assert np.isfinite(result[required].to_numpy(float)).all()
    assert ((result[percentiles]>=0)&(result[percentiles]<=100)).all().all()
    directions=pd.read_parquet(ANALYSIS/'included_ADMET_directions.parquet')
    save(directions,'ADMET_endpoint_directions')
    unchanged=all(sha(EXP/p)==h for p,h in source_hashes.items());assert unchanged
    audit=dict(complete=True,created_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),
        CNNscore_cutoff=.8,selection='Best affinity among saved poses with CNNscore >= 0.80; then rank molecules by affinity, ChEMBL ID, dock_id',
        A_eligible_n=len(pools['A']),B_eligible_n=len(pools['B']),A_selected_n=10,B_selected_n=10,
        selected_unique_structures=result.dock_id.nunique(),overlap_between_tracks=0,
        Tanimoto_reference_n=447,Morgan=dict(radius=2,bits=2048,includeChirality=True),
        similarity_recomputed_all_20=True,similarity_max_abs_difference=float(abs(result.max_tanimoto_recomputed-result.max_tanimoto_jh2_447).max()),
        ADMET_reference_n=2579,annotations_reused_from_existing_top200=True,
        ADMET_solubility_filtering=False,missing_required_annotations=0,
        pocket_cutoff_A=5.0,pocket_atom_selection='Ligand and receptor heavy atoms only; any atom pair <= 5 A includes the residue',
        contact_residue_rows=len(contacts),contact_atom_pair_rows=len(pairs),
        receptor=str(RECEPTOR.relative_to(EXP)),coordinates_unchanged=True,new_docking_performed=False,
        source_hashes_unchanged=unchanged,source_sha256=source_hashes,
        versions=dict(python=platform.python_version(),rdkit=rdBase.rdkitVersion,pandas=pd.__version__,numpy=np.__version__))
    write_json('selection_audit.json',audit)
    print(json.dumps({k:v for k,v in audit.items() if k!='source_sha256'},ensure_ascii=False),flush=True)
    print(result[['candidate_label','chembl_id','affinity','CNNscore','CNNaffinity','membership_group',
                  'max_tanimoto_jh2_447','pred_logS_professor_log10_mol_L','n_contact_residues']].to_string(index=False))

if __name__=='__main__': main()
