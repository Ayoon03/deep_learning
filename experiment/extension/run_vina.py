from __future__ import annotations
import json,hashlib,subprocess,sys,platform,shutil
from pathlib import Path
import numpy as np,pandas as pd,rdkit
from rdkit import Chem
from rdkit.Chem import AllChem,rdMolAlign
from scipy.stats import spearmanr
ROOT=Path(__file__).resolve().parents[2]; OUT=Path(__file__).resolve().parent
DOCK=OUT/'vina'; INPUT=DOCK/'inputs'; POSES=DOCK/'poses';
for d in [INPUT,POSES]: d.mkdir(parents=True,exist_ok=True)
BOX=json.loads((ROOT/'experiment/receptor/docking_box.json').read_text(encoding='utf-8'))
CENTER=BOX['center']; SIZE=BOX['size']
VINA=OUT/'tools/vina_1.2.7_win.exe'
PREP_LIG=Path(shutil.which('mk_prepare_ligand.exe') or shutil.which('mk_prepare_ligand'))
EXPORT=Path(shutil.which('mk_export.exe') or shutil.which('mk_export'))
SEED=20261130; EXHAUSTIVENESS=16; NUM_MODES=9; CPU=8

def sha(p): return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def main():
    rows=[]
    finals=pd.read_csv(ROOT/'experiment/final_selection/final_candidates_5.csv')
    for _,r in finals.iterrows(): rows.append({'id':r.candidate_label,'smiles':r.model_smiles,'gnina_CNNscore':float(r.CNNscore),'gnina_affinity':float(r.affinity)})
    chem=json.loads((OUT/'chembl4435170_source.json').read_text(encoding='utf-8'))
    rows.append({'id':'CHEMBL4435170_deucravacitinib','smiles':chem['molecule_structures']['canonical_smiles']})
    zsb=next(m for m in Chem.SDMolSupplier(str(ROOT/'experiment/receptor/8S9A_ZSB_A901.sdf'),removeHs=True) if m)
    rows.append({'id':'ZSB_cocrystal','smiles':Chem.MolToSmiles(zsb),'reference_ZSB':True})
    # Existing GNINA ZSB redocking uses the protonated receptor preparation.
    gz=next(m for m in Chem.SDMolSupplier(str(ROOT/'experiment/redocking/standard_HIS_poses.sdf'),removeHs=True) if m)
    rows[-1]['gnina_CNNscore']=float(gz.GetProp('CNNscore'))
    rows[-1]['gnina_affinity']=float(gz.GetProp('minimizedAffinity'))
    prepared=[]
    for r in rows:
        if r.get('reference_ZSB'):
            mol=Chem.Mol(zsb)
            mol=Chem.AddHs(mol,addCoords=True)
            # Keep the crystallographic heavy-atom coordinates; no minimization.
        else:
            mol=Chem.MolFromSmiles(r['smiles'])
            if mol is None: raise ValueError('Invalid input '+r['id'])
            mol=Chem.AddHs(mol)
            params=AllChem.ETKDGv3(); params.randomSeed=SEED; params.numThreads=1
            if AllChem.EmbedMolecule(mol,params)<0: raise RuntimeError('3D embedding failed '+r['id'])
            if AllChem.MMFFHasAllMoleculeParams(mol): AllChem.MMFFOptimizeMolecule(mol,mmffVariant='MMFF94s',maxIters=500)
            else: AllChem.UFFOptimizeMolecule(mol,maxIters=500)
        mol.SetProp('_Name',r['id'])
        path=INPUT/f"{r['id']}.sdf"
        w=Chem.SDWriter(str(path)); w.write(mol); w.close()
        pdbqt=INPUT/f"{r['id']}.pdbqt"
        cmd=[str(PREP_LIG),'-i',str(path),'-o',str(pdbqt)]
        run=subprocess.run(cmd,capture_output=True,text=True,encoding='utf-8',errors='replace')
        if run.returncode: raise RuntimeError(f"Meeko ligand prep failed {r['id']}: {run.stdout}\n{run.stderr}")
        r['sdf_input']=path.relative_to(OUT).as_posix(); r['pdbqt_input']=pdbqt.relative_to(OUT).as_posix()
        r['input_sha256']=sha(path); r['prepared_pdbqt_sha256']=sha(pdbqt)
        prepared.append(r)
    rec=OUT/'8S9A_A.pdbqt'
    if not rec.exists(): raise FileNotFoundError(rec)
    results=[]; commands=[]
    for r in prepared:
        out=POSES/f"{r['id']}.pdbqt"; log=POSES/f"{r['id']}.log"
        cmd=[str(VINA),'--receptor',str(rec),'--ligand',str(INPUT/f"{r['id']}.pdbqt"),
            '--center_x',str(CENTER[0]),'--center_y',str(CENTER[1]),'--center_z',str(CENTER[2]),
            '--size_x',str(SIZE[0]),'--size_y',str(SIZE[1]),'--size_z',str(SIZE[2]),
            '--scoring','vina','--exhaustiveness',str(EXHAUSTIVENESS),'--num_modes',str(NUM_MODES),
            '--seed',str(SEED),'--cpu',str(CPU),'--out',str(out)]
        run=subprocess.run(cmd,capture_output=True,text=True,encoding='utf-8',errors='replace')
        text=run.stdout+'\n'+run.stderr; log.write_text(text,encoding='utf-8')
        if run.returncode: raise RuntimeError(f"Vina failed {r['id']}: {text[-3000:]}")
        table=[]
        in_table=False
        for line in text.splitlines():
            if line.strip().startswith('mode |') or line.strip().startswith('mode | affinity'):
                in_table=True; continue
            if in_table and line.strip().startswith('-----'): continue
            if in_table:
                tok=line.split()
                if tok and tok[0].isdigit():
                    try: table.append({'mode':int(tok[0]),'affinity_kcal_mol':float(tok[1]),'rmsd_lb':float(tok[2]),'rmsd_ub':float(tok[3])})
                    except (ValueError,IndexError): pass
                elif table: break
        if not table:
            import re
            mm=re.search(r'1\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)',text)
            if not mm: raise RuntimeError(f"Could not parse Vina score for {r['id']}")
            table=[{'mode':1,'affinity_kcal_mol':float(mm.group(1)),'rmsd_lb':float(mm.group(2)),'rmsd_ub':float(mm.group(3))}]
        r['vina_affinity_kcal_mol']=table[0]['affinity_kcal_mol']; r['poses_returned']=len(table)
        r['pose_table']=table; r['pose_file']=out.relative_to(OUT).as_posix(); r['pose_sha256']=sha(out)
        sdf=POSES/f"{r['id']}.sdf"
        ex=[str(EXPORT),'-s',str(sdf),str(out)]
        er=subprocess.run(ex,capture_output=True,text=True,encoding='utf-8',errors='replace')
        if er.returncode: raise RuntimeError(f"Meeko export failed {r['id']}: {er.stdout}\n{er.stderr}")
        if r.get('reference_ZSB'):
            docked=next(m for m in Chem.SDMolSupplier(str(sdf),removeHs=True) if m)
            if docked.GetNumHeavyAtoms()!=zsb.GetNumHeavyAtoms(): raise RuntimeError('ZSB atom count changed')
            # No alignment: docking RMSD is measured in the receptor coordinate frame, with graph symmetry correction.
            r['ZSB_heavy_atom_RMSD_no_alignment_A']=float(rdMolAlign.CalcRMS(docked,zsb))
        commands.append({'compound':r['id'],'command':cmd,'returncode':run.returncode,'stdout_tail':text[-3000:]})
        results.append(r)
    # GNINA-vs-Vina rank correlations on the six compounds with stored, matching GNINA measurements.
    common=[r for r in results if 'gnina_CNNscore' in r]
    corr={'n_common':len(common),'compounds':[r['id'] for r in common],
        'spearman_vina_affinity_vs_gnina_CNNscore':float(spearmanr([-r['vina_affinity_kcal_mol'] for r in common],[r['gnina_CNNscore'] for r in common]).statistic),
        'spearman_vina_affinity_vs_gnina_affinity':float(spearmanr([r['vina_affinity_kcal_mol'] for r in common],[r['gnina_affinity'] for r in common]).statistic),
        'limitation':'Only existing GNINA scores are available for the five final candidates and archived ZSB redocking; CHEMBL4435170 has no matching GNINA score. The historical final-candidate GNINA results were not newly run with this batch.'}
    result={'target':'TYK2 JH2, 8S9A chain A','receptor':{'path':'experiment/extension/8S9A_A.pdbqt','source':'experiment/receptor/8S9A_A_receptor.pdb','deleted_residue':'A:791','reason':'Meeko residue template mismatch caused by zero-occupancy terminal side-chain atoms; residue is outside the 22 A search box.'},
        'box':{'center_A':CENTER,'size_A':SIZE},'settings':{'scoring':'vina','seed':SEED,'exhaustiveness':EXHAUSTIVENESS,'num_modes':NUM_MODES,'cpu':CPU},
        'versions':{'AutoDock_Vina':'1.2.7','Meeko':'0.9.0','RDKit':rdkit.__version__,'Python':platform.python_version()},
        'ZSB_redocking_RMSD_A':next(r['ZSB_heavy_atom_RMSD_no_alignment_A'] for r in results if r.get('reference_ZSB')),
        'rank_correlations':corr,'compounds':results,'commands':commands}
    (OUT/'vina_results.json').write_text(json.dumps(result,indent=2,allow_nan=False),encoding='utf-8')
    pd.DataFrame([{k:r.get(k) for k in ['id','vina_affinity_kcal_mol','gnina_CNNscore','gnina_affinity','poses_returned','ZSB_heavy_atom_RMSD_no_alignment_A']} for r in results]).to_csv(OUT/'vina_rank_comparison.csv',index=False)
    print(json.dumps({'ZSB_RMSD_A':result['ZSB_redocking_RMSD_A'],'rank_correlations':corr,
        'scores':[{k:r.get(k) for k in ['id','vina_affinity_kcal_mol','gnina_CNNscore','gnina_affinity']} for r in results]},indent=2))
if __name__=='__main__': main()
