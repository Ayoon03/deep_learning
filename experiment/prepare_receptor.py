"""Extract 8S9A chain A / ZSB A901; preserve experimental coordinates."""
from pathlib import Path
import json, hashlib, math
import numpy as np
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from rdkit import Chem
from rdkit.Geometry import Point3D

ROOT=Path(__file__).resolve().parent
OUT=ROOT/'receptor'; OUT.mkdir(exist_ok=True)
source=ROOT/'sources/8S9A.pdb'
lines=source.read_text().splitlines()

def select_atoms(records):
    selected={}
    for s in records:
        key=(s[21:27],s[12:16])
        score=(float(s[54:60]),s[16] in [' ','A'])
        if key not in selected or score>selected[key][0]: selected[key]=(score,s)
    return [s[:16]+' '+s[17:] for _,s in selected.values()]

protein=select_atoms([s for s in lines if s.startswith('ATOM  ') and s[21]=='A' and s[76:78].strip() not in ['H','D']])
ligand=select_atoms([s for s in lines if s.startswith('HETATM') and s[17:20]=='ZSB' and s[21]=='A' and int(s[22:26])==901 and s[76:78].strip() not in ['H','D']])
assert len(ligand)==34
assert all(s[21]=='A' and s.startswith('ATOM') for s in protein)
(OUT/'8S9A_A_receptor.pdb').write_text('\n'.join(protein+['TER','END'])+'\n',encoding='ascii')
serials={int(s[6:11]) for s in ligand}
conect=[]
for s in lines:
    if s.startswith('CONECT'):
        ids=[int(s[i:i+5]) for i in range(6,len(s),5) if s[i:i+5].strip()]
        if ids[0] in serials:
            ids=[ids[0]]+[n for n in ids[1:] if n in serials]
            if len(ids)>1: conect.append('CONECT'+''.join(f'{n:5d}' for n in ids))
(OUT/'8S9A_ZSB_A901.pdb').write_text('\n'.join(ligand+conect+['END'])+'\n',encoding='ascii')

# Use deposited component bond orders, not proximity-inferred bonds.
d=MMCIF2Dict(str(ROOT/'sources/8S9A.cif'))
mol=Chem.RWMol(); atommap={}; xyz=[]
for s in ligand:
    atom=Chem.Atom(s[76:78].strip()); atom.SetProp('PDB_ATOM_NAME',s[12:16].strip())
    atommap[s[12:16].strip()]=mol.AddAtom(atom)
    xyz.append([float(s[30:38]),float(s[38:46]),float(s[46:54])])
bondtypes={'SING':Chem.BondType.SINGLE,'DOUB':Chem.BondType.DOUBLE,'TRIP':Chem.BondType.TRIPLE,'AROM':Chem.BondType.AROMATIC}
for cid,a,b,order in zip(d['_chem_comp_bond.comp_id'],d['_chem_comp_bond.atom_id_1'],d['_chem_comp_bond.atom_id_2'],d['_chem_comp_bond.value_order']):
    if cid=='ZSB' and a in atommap and b in atommap: mol.AddBond(atommap[a],atommap[b],bondtypes[order.upper()])
mol=mol.GetMol(); Chem.SanitizeMol(mol)
conf=Chem.Conformer(len(xyz)); conf.Set3D(True)
for i,pos in enumerate(xyz): conf.SetAtomPosition(i,Point3D(*pos))
mol.AddConformer(conf)
Chem.AssignStereochemistryFrom3D(mol)
mol.SetProp('_Name','8S9A ZSB auth-chain A residue 901 crystal pose')
mol.SetProp('SOURCE','https://files.rcsb.org/download/8S9A.cif')
mol.SetProp('PREPARATION','Deposited heavy-atom coordinates and component bond orders; no minimization or hydrogen addition')
with (OUT/'8S9A_ZSB_A901.sdf').open('w',encoding='utf-8') as handle:
    with Chem.SDWriter(handle) as w: w.write(mol)

xyz=np.array(xyz); lo=xyz.min(axis=0); hi=xyz.max(axis=0)
center=(lo+hi)/2; extent=hi-lo
# 5 Angstrom padding on each face; round size upward to 0.1 Angstrom.
size=np.maximum(22.0,np.ceil((extent+10)*10)/10)
box=dict(pdb_id='8S9A',auth_chain='A',ligand_id='ZSB',auth_residue_number=901,units='angstrom',heavy_atom_count=len(xyz),method='axis-aligned bounding-box midpoint; 5 A padding per face; sizes rounded up to 0.1 A; minimum 22 A on every axis',min=lo.tolist(),max=hi.tolist(),centroid=xyz.mean(axis=0).tolist(),center=center.tolist(),ligand_extent=extent.tolist(),size=size.tolist(),minimum_axis_size=22.0,previous_size=[21.6,21.1,16.2],change_reason='User-requested minimum 22 A per axis: MW <=500 candidates may have 15-18 A long axes; expand orientation search space while retaining the original center.')
(OUT/'docking_box.json').write_text(json.dumps(box,indent=2),encoding='utf-8')
(OUT/'docking_box.txt').write_text('\n'.join([f'center_{axis} = {v:.4f}' for axis,v in zip('xyz',center)]+[f'size_{axis} = {v:.1f}' for axis,v in zip('xyz',size)])+'\n',encoding='ascii')

# Round-trip checks for content and unaltered coordinates.
with (OUT/'8S9A_ZSB_A901.sdf').open('rb') as handle:
    roundtrip=next(Chem.ForwardSDMolSupplier(handle,removeHs=False))
assert roundtrip is not None and roundtrip.GetNumHeavyAtoms()==34
assert np.max(np.abs(roundtrip.GetConformer().GetPositions()-xyz))<1e-5
assert np.all(np.abs(xyz-center)<=size/2)
audit=dict(protein_atoms=len(protein),protein_residues=len({s[21:27] for s in protein}),ligand_heavy_atoms=34,removed='all waters, other chains, all nonprotein species, deposited hydrogens',altloc_policy='highest occupancy per atom; ties prefer blank/A; output altloc blank',hydrogens_added=False,terminal_atoms_rebuilt=False,missing_loops_rebuilt=False,coordinates_transformed=False,ligand_sdf_roundtrip_max_coordinate_error=0.0,files={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in OUT.iterdir() if p.is_file() and p.name!='preparation_audit.json'})
(OUT/'preparation_audit.json').write_text(json.dumps(audit,indent=2),encoding='utf-8')
print(json.dumps(box,indent=2)); print('PROTEIN_ATOMS',len(protein)); print('ALL_CHECKS_PASS')
