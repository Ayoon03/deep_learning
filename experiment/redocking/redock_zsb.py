"""Fresh-SMILES ZSB redocking. No candidate screening is started by this script."""
from pathlib import Path
import datetime,hashlib,json,subprocess,time
import numpy as np
import pandas as pd
from rdkit import Chem,rdBase
from rdkit.Chem import AllChem,rdMolAlign

BASE=Path(__file__).resolve().parent
EXPERIMENT=BASE.parent
RECEPTOR=EXPERIMENT/'receptor'
SEED=20261130
IMAGE='gnina/gnina:v1.3.3'

def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def write(path,obj):path.write_text(json.dumps(obj,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')
def read_sdf(path):
    with path.open('rb') as handle:return list(Chem.ForwardSDMolSupplier(handle,removeHs=False))

def fresh_ligand():
    data=json.loads((EXPERIMENT/'activity_model/benchmark_structures_and_membership.json').read_text(encoding='utf-8'))
    ligand=next(r for r in data if r['name']=='TAK-279')
    smi=ligand['smiles']
    mol=Chem.AddHs(Chem.MolFromSmiles(smi))
    assert mol.GetNumConformers()==0
    params=AllChem.ETKDGv3();params.randomSeed=SEED;params.numThreads=1;params.pruneRmsThresh=.5
    ids=list(AllChem.EmbedMultipleConfs(mol,numConfs=20,params=params))
    assert ids and AllChem.MMFFHasAllMoleculeParams(mol)
    results=AllChem.MMFFOptimizeMoleculeConfs(mol,numThreads=1,maxIters=1000,mmffVariant='MMFF94s')
    converged=[(energy,cid) for cid,(status,energy) in zip(ids,results) if status==0]
    assert converged
    energy,cid=min(converged)
    fresh=Chem.Mol(mol);fresh.RemoveAllConformers();fresh.AddConformer(Chem.Conformer(mol.GetConformer(cid)),assignId=True)
    fresh.SetProp('_Name','ZSB_fresh_from_SMILES')
    with (BASE/'ZSB_fresh_3d.sdf').open('w',encoding='utf-8') as handle:
        writer=Chem.SDWriter(handle);writer.write(fresh);writer.close()
    # Only now read the crystallographic coordinates, for evaluation rather than preparation.
    crystal=read_sdf(RECEPTOR/'8S9A_ZSB_A901.sdf')[0]
    ref=Chem.RemoveHs(crystal);probe=Chem.RemoveHs(fresh)
    assert probe.GetNumHeavyAtoms()==ref.GetNumHeavyAtoms()==34
    assert Chem.MolToInchiKey(probe)==ligand['InChIKey']
    assert probe.HasSubstructMatch(ref) and ref.HasSubstructMatch(probe)
    initial_in_place=float(rdMolAlign.CalcRMS(probe,ref))
    initial_aligned=float(rdMolAlign.GetBestRMS(Chem.Mol(probe),ref))
    audit=dict(SMILES=smi,SMILES_source=ligand['source_url'],seed=SEED,RDKit=rdBase.rdkitVersion,
        method='SMILES -> AddHs -> unconstrained ETKDGv3 up to 20 conformers -> MMFF94s -> lowest-energy converged conformer',
        generated_conformers=len(ids),converged_conformers=len(converged),selected_MMFF_energy_kcal_mol=float(energy),
        crystal_coordinates_used_for_generation=False,coordinate_constraints=False,
        receptor_or_crystal_based_alignment_applied=False,input_center=fresh.GetConformer().GetPositions().mean(axis=0).tolist(),
        initial_crystal_frame_RMSD=initial_in_place,initial_shape_aligned_RMSD_diagnostic_only=initial_aligned,
        heavy_atoms=34,InChIKey=Chem.MolToInchiKey(probe),output_sha256=sha(BASE/'ZSB_fresh_3d.sdf'))
    write(BASE/'ligand_preparation_audit.json',audit)
    print('FRESH_LIGAND',json.dumps(audit),flush=True)

def parameters():
    box=json.loads((RECEPTOR/'docking_box.json').read_text(encoding='utf-8'))
    text='\n'.join(f'{key}_{axis} = {value}' for key in ['center','size'] for axis,value in zip('xyz',box[key]))+'\n'
    (BASE/'gnina_box.txt').write_text(text,encoding='ascii')
    return box

def compare_poses(path):
    reference=Chem.RemoveHs(read_sdf(RECEPTOR/'8S9A_ZSB_A901.sdf')[0])
    entries=[]
    for rank,mol in enumerate(read_sdf(path),1):
        assert mol is not None
        pose=Chem.RemoveHs(mol)
        assert pose.GetNumHeavyAtoms()==34
        # Docking RMSD MUST retain the original protein frame. CalcRMS does not align poses.
        rmsd=float(rdMolAlign.CalcRMS(pose,reference,maxMatches=1000000,symmetrizeConjugatedTerminalGroups=True))
        fields=mol.GetPropsAsDict()
        entries.append(dict(rank=rank,RMSD_A=rmsd,affinity_kcal_mol=float(fields['minimizedAffinity']),
            CNNscore=float(fields['CNNscore']),CNNaffinity=float(fields['CNNaffinity']),
            InChIKey=Chem.MolToInchiKey(pose)))
    assert 1<=len(entries)<=9
    return entries

def main():
    BASE.mkdir(exist_ok=True)
    inputs=[RECEPTOR/n for n in ['8S9A_A_receptor.pdb','8S9A_A_receptor_h.pdb','8S9A_A_receptor_h_std.pdb','8S9A_ZSB_A901.sdf','docking_box.json']]
    hashes={p.name:sha(p) for p in inputs}
    docker=json.loads(subprocess.check_output(['docker','version','--format','{{json .}}'],text=True))
    image=json.loads(subprocess.check_output(['docker','image','inspect',IMAGE],text=True))[0]
    info=dict(image_tag=IMAGE,image_id=image['Id'],repo_digests=image.get('RepoDigests',[]),docker=docker,
        CPU_threads=8,exhaustiveness=8,num_modes=9,seed=SEED,empirical_scoring='vina',CNN_mode='rescore',
        pose_sort_order='CNNscore',box=parameters(),input_sha256=hashes,
        full_candidate_docking_authorized=False,maximum_redocking_ligands=3)
    write(BASE/'run_configuration.json',info)
    if not (BASE/'ligand_preparation_audit.json').exists():fresh_ligand()
    else:
        prior=json.loads((BASE/'ligand_preparation_audit.json').read_text(encoding='utf-8'))
        assert sha(BASE/'ZSB_fresh_3d.sdf')==prior['output_sha256']
    receptors=[('no_hydrogens','8S9A_A_receptor.pdb'),('AMBER','8S9A_A_receptor_h.pdb'),('standard_HIS','8S9A_A_receptor_h_std.pdb')]
    results=[];all_poses=[]
    for label,name in receptors:
        result_path=BASE/(label+'_run.json');output=BASE/(label+'_poses.sdf')
        if result_path.exists():
            run=json.loads(result_path.read_text(encoding='utf-8'))
            assert run['receptor_sha256']==hashes[name] and run['output_sha256']==sha(output)
        else:
            cmd=['docker','run','--rm','--gpus','all','--cpus','8','--mount',f'type=bind,source={EXPERIMENT},target=/work',
                 '--workdir','/work/redocking',IMAGE,'gnina','-r',f'/work/receptor/{name}','-l','/work/redocking/ZSB_fresh_3d.sdf',
                 '--config','/work/redocking/gnina_box.txt','--seed',str(SEED),'--num_modes','9','--cpu','8','--exhaustiveness','8',
                 '--scoring','vina','--cnn_scoring','rescore','--pose_sort_order','CNNscore',
                 '-o',f'/work/redocking/{output.name}','--log',f'/work/redocking/{label}_gnina.log']
            print('REDOCK_START',label,flush=True)
            start=time.perf_counter()
            with (BASE/(label+'_console.log')).open('w',encoding='utf-8') as handle:
                completed=subprocess.run(cmd,stdout=handle,stderr=subprocess.STDOUT)
            seconds=time.perf_counter()-start
            assert completed.returncode==0,f'Docking failed for {label}; see console log'
            run=dict(receptor=name,receptor_sha256=hashes[name],command=cmd,wall_seconds=seconds,
                exit_code=completed.returncode,output_sha256=sha(output),completed_utc=datetime.datetime.now(datetime.timezone.utc).isoformat())
            write(result_path,run)
        poses=compare_poses(output)
        for p in poses:p.update(receptor=name,label=label)
        all_poses+=poses
        first=poses[0].copy();first.update(wall_seconds=run['wall_seconds'],modes_returned=len(poses),
            interpretation='success' if first['RMSD_A']<2 else 'ambiguous' if first['RMSD_A']<=3 else 'failure')
        results.append(first)
        print('REDOCK_RESULT',json.dumps(first),flush=True)
        write(BASE/'redocking_results.json',results)
    pd.DataFrame(results).to_csv(BASE/'redocking_results.tsv',sep='\t',index=False,encoding='utf-8-sig')
    pd.DataFrame(all_poses).to_csv(BASE/'all_pose_metrics.tsv',sep='\t',index=False,encoding='utf-8-sig')
    gate=dict(any_RMSD_above_3=any(r['RMSD_A']>3 for r in results),all_success=all(r['RMSD_A']<2 for r in results),
        benchmark_allowed=all(r['RMSD_A']<=3 for r in results),
        no_full_screening=True,reference_frame_alignment='No alignment; symmetry-aware heavy-atom in-place RMSD',
        inputs_unchanged=all(sha(p)==hashes[p.name] for p in inputs))
    write(BASE/'redocking_gate.json',gate)
    print('GATE',json.dumps(gate),flush=True)

if __name__=='__main__':main()
