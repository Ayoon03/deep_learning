"""Reproducible pH 7.4 preparation and audit; keep original receptor unchanged."""
from pathlib import Path
import hashlib, json, subprocess, sys, datetime
from importlib.metadata import version
import numpy as np

ROOT=Path(__file__).resolve().parent
REC=ROOT/'receptor'
original=REC/'8S9A_A_receptor.pdb'
output=REC/'8S9A_A_receptor_h.pdb'
def sha(path): return hashlib.sha256(path.read_bytes()).hexdigest()
def atoms(path):
    rows=[]
    for s in path.read_text().splitlines():
        if s.startswith(('ATOM  ','HETATM')):
            rows.append(dict(chain=s[21],resnum=int(s[22:26]),icode=s[26],resname=s[17:20].strip(),name=s[12:16].strip(),element=s[76:78].strip(),xyz=[float(s[30:38]),float(s[38:46]),float(s[46:54])]))
    return rows
def key(a): return (a['chain'],a['resnum'],a['icode'],a['name'])

before=sha(original)
args=['-m','pdb2pqr','--ff=AMBER','--ffout=AMBER','--keep-chain','--titration-state-method=propka','--with-ph=7.4','--nodebump','--pdb-output=8S9A_A_receptor_h.pdb','8S9A_A_receptor.pdb','8S9A_A_receptor_h.pqr']
if '--audit-existing' not in sys.argv:
    with (REC/'protonation_pH7_4.log').open('w',encoding='utf-8') as log:
        subprocess.run([sys.executable,*args],cwd=REC,stdout=log,stderr=subprocess.STDOUT,check=True)
assert sha(original)==before
assert before=='046da53b75e996b11b29f772b04717d952d2bb19e5d6e3f0fa0dc02591a0341c'
source_atoms=atoms(original); prepared=atoms(output)
orig_heavy={key(a):a for a in source_atoms if a['element'] not in ['H','D']}
out_heavy={key(a):a for a in prepared if a['element'] not in ['H','D']}
assert not orig_heavy.keys()-out_heavy.keys()
assert {a['chain'] for a in prepared}=={'A'}
assert not any(a['resname'] in ['HOH','WAT','ZSB'] for a in prepared)
h_before=sum(a['element']=='H' for a in source_atoms)
h_after=sum(a['element']=='H' for a in prepared)
assert h_before==0 and h_after>0
changed=[]
for k,a in orig_heavy.items():
    distance=float(np.linalg.norm(np.array(a['xyz'])-np.array(out_heavy[k]['xyz'])))
    if distance>1e-4: changed.append(dict(chain=k[0],resnum=k[1],atom=k[3],displacement_angstrom=distance))
added=[out_heavy[k] for k in out_heavy.keys()-orig_heavy.keys()]
pocket=json.loads((ROOT/'structure_audit.json').read_text())['8S9A']['chains']['A']['pocket_residues']
pocketnums={r['number'] for r in pocket}
assert not any(a['resnum'] in pocketnums for a in changed)
renames=sorted({(a['resnum'],a['resname'],out_heavy[k]['resname']) for k,a in orig_heavy.items() if a['resname']!=out_heavy[k]['resname']})
audit_path=REC/'preparation_audit.json'
audit=json.loads(audit_path.read_text())
audit.setdefault('initial_heavy_atom_preparation',{k:audit[k] for k in ['protein_atoms','protein_residues','hydrogens_added','coordinates_transformed']})
audit['initial_heavy_atom_preparation'].pop('missing_atoms_or_loops_built',None)
audit['initial_heavy_atom_preparation'].update(terminal_atoms_rebuilt=False,missing_loops_rebuilt=False)
audit['hydrogens_added']=True
audit['protein_atoms']=len(prepared)
audit.pop('missing_atoms_or_loops_built',None)
audit['terminal_atoms_rebuilt']=bool(added)
audit['terminal_atoms_rebuilt_details']=[dict(chain=a['chain'],residue_number=a['resnum'],residue_name=a['resname'],atom_name=a['name']) for a in added]
audit['missing_loops_rebuilt']=False
audit['summary_scope']='Current hydrogenated receptor; initial values preserved under initial_heavy_atom_preparation. Only terminal OXT rebuilt; no missing residues/loops rebuilt. coordinates_transformed refers to rigid-body translation/rotation, not local side-chain optimization.'
audit['protonation']={
    'pH':7.4,'tool':'PDB2PQR','version':version('pdb2pqr'),'pKa_tool':'PROPKA','pKa_tool_version':version('propka'),
    'force_field':'AMBER','output_naming':'AMBER','hydrogen_bond_optimization':True,'debumping':False,
    'input_file':original.name,'output_file':output.name,'input_sha256_before':before,'input_sha256_after':sha(original),'original_preserved':True,
    'command':['python',*args],'command_working_directory':'experiment/receptor',
    'input_hydrogen_count':h_before,'output_hydrogen_count':h_after,'added_hydrogen_count':h_after-h_before,
    'output_atom_count':len(prepared),'output_heavy_atom_count':len(out_heavy),'output_residue_count':len({(a['chain'],a['resnum'],a['icode']) for a in prepared}),
    'added_heavy_atoms':added,'removed_heavy_atoms':[],'changed_original_heavy_atoms':changed,
    'max_original_heavy_atom_displacement_angstrom':max([r['displacement_angstrom'] for r in changed],default=0),
    'observed_5A_pocket_heavy_coordinates_unchanged':True,'protonation_residue_renaming':renames,
    'terminus_model':'Observed chain ends SER577 / ARG868 treated as termini; ARG868 OXT rebuilt. Internal missing loops not rebuilt.',
    'warnings':['Backbone gaps VAL610-GLN635 and PRO785-SER790 remain.', 'PROPKA reports backbone-nitrogen group interaction-atom warnings at GLN635 and SER790 (gap boundaries); see log. Their distances to the ligand exceed 5 A.', 'Protonation is a model-based pH 7.4 assignment for the incomplete isolated construct, not an experimental protonation measurement.'],
    'log':'protonation_pH7_4.log','prepared_utc':datetime.datetime.now(datetime.timezone.utc).isoformat()
}
box_path=REC/'docking_box.json'
box=json.loads(box_path.read_text()); old=box['size']
box['size']=[max(22.0,x) for x in old]
box['minimum_axis_size']=22.0
box['previous_size']=[21.6,21.1,16.2]
box['method']='axis-aligned bounding-box midpoint unchanged; max(22 A, ligand extent plus 10 A rounded up to 0.1 A) per axis'
box['change_reason']='User-requested minimum 22 A per axis: MW <=500 candidates may have 15-18 A long axes; avoid restricting pose/orientation search, especially with previous 16.2 A Z dimension.'
assert box['center']==[9.3595,-36.2905,26.556]
box_path.write_text(json.dumps(box,indent=2),encoding='utf-8')
(REC/'docking_box.txt').write_text('\n'.join([f'center_{axis} = {v:.4f}' for axis,v in zip('xyz',box['center'])]+[f'size_{axis} = {v:.1f}' for axis,v in zip('xyz',box['size'])])+'\n',encoding='ascii')
audit['files']={p.name:sha(p) for p in REC.iterdir() if p.is_file() and p.name!='preparation_audit.json'}
audit_path.write_text(json.dumps(audit,indent=2),encoding='utf-8')
print(json.dumps(dict(hydrogens_added=h_after-h_before,total_atoms=len(prepared),added_heavy_atoms=len(added),original_preserved=True,box_center=box['center'],box_size=box['size']),indent=2))
