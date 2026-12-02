"""Audit deposited sequence, missing residues/atoms and ligand neighbourhoods."""
from pathlib import Path
import json
import numpy as np
from Bio.PDB import MMCIFParser
from Bio.PDB.MMCIF2Dict import MMCIF2Dict

ROOT=Path(__file__).resolve().parent
RAW=ROOT/'sources'
uniprot=json.loads((RAW/'P29597.json').read_text())['sequence']['value']

def category(d,prefix):
    keys=[k for k in d if k.startswith(prefix+'.')]
    return [dict(zip([k.split('.',1)[1] for k in keys],row)) for row in zip(*(d[k] for k in keys))]

def groups(nums):
    result=[]
    for n in sorted(set(nums)):
        if not result or n>result[-1][-1]+1: result.append([n])
        else: result[-1].append(n)
    return result

reports={}
for code,ligid in [('8S9A','ZSB'),('6NZP','LB7')]:
    path=RAW/f'{code}.cif'
    d=MMCIF2Dict(str(path)); model=MMCIFParser(QUIET=True).get_structure(code,path)[0]
    seq=d['_entity_poly.pdbx_seq_one_letter_code_can'][0].replace('\n','')
    assert seq.endswith(uniprot[574:869]), 'Native construct differs from UniProt'
    chains={}
    for chain in model:
        ligs=[r for r in chain if r.resname==ligid]
        if not ligs: continue
        assert len(ligs)==1
        lig=ligs[0]; xyz=np.array([a.coord.astype(float) for a in lig if a.element not in ['H','D']])
        def distance(res):
            coords=np.array([a.coord.astype(float) for a in res if a.element not in ['H','D']])
            return float(np.linalg.norm(coords[:,None,:]-xyz[None,:,:],axis=2).min())
        observed={r.id[1]:r for r in chain if r.id[0]==' '}
        pocket=[dict(residue=r.resname,number=n,min_distance=distance(r)) for n,r in observed.items() if distance(r)<=5]
        missing=[r for r in category(d,'_pdbx_unobs_or_zero_occ_residues') if r['auth_asym_id']==chain.id]
        gaps=[]
        for g in groups([int(r['auth_seq_id']) for r in missing]):
            anchors=[]
            for n in [g[0]-1,g[-1]+1]:
                if n in observed: anchors.append(dict(number=n,residue=observed[n].resname,min_distance=distance(observed[n])))
            gaps.append(dict(start=g[0],end=g[-1],anchors=anchors))
        missing_atoms=[r for r in category(d,'_pdbx_unobs_or_zero_occ_atoms') if r['auth_asym_id']==chain.id]
        near_incomplete=[]
        for n in sorted({int(r['auth_seq_id']) for r in missing_atoms}):
            if n in observed and distance(observed[n])<=5:
                near_incomplete.append(dict(number=n,residue=observed[n].resname,min_distance=distance(observed[n]),missing_atoms=[r['auth_atom_id'] for r in missing_atoms if int(r['auth_seq_id'])==n]))
        chains[chain.id]=dict(ligand=ligid,ligand_resnum=lig.id[1],ligand_heavy_atoms=len(xyz),ligand_occupancies=sorted({a.occupancy for a in lig}),ligand_mean_B=float(np.mean([a.bfactor for a in lig])),observed_residues=len(observed),missing_residues=len(missing),gaps=gaps,pocket_residues=pocket,pocket_incomplete_residues=near_incomplete,ligand_min=xyz.min(axis=0).tolist(),ligand_max=xyz.max(axis=0).tolist())
    reports[code]=dict(resolution=d['_refine.ls_d_res_high'][0],native_sequence_matches_P29597_575_869=True,construct_length=len(seq),N_terminal_tag=seq[:-295],chains=chains)
(ROOT/'structure_audit.json').write_text(json.dumps(reports,indent=2),encoding='utf-8')
for code,report in reports.items():
    print(code, 'sequence_match',report['native_sequence_matches_P29597_575_869'])
    for chain,r in report['chains'].items():
        print(chain, 'ligand',r['ligand'],r['ligand_resnum'],'heavy',r['ligand_heavy_atoms'],'B',round(r['ligand_mean_B'],2),'missing',r['missing_residues'])
        print('gaps',r['gaps']); print('incomplete pocket',r['pocket_incomplete_residues'])
