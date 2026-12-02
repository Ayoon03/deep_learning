"""Change only histidine residue names; preserve all atom records otherwise."""
from pathlib import Path
import csv
import hashlib
import json

ROOT = Path(__file__).resolve().parent
REC = ROOT / 'receptor'
amber = REC / '8S9A_A_receptor_h.pdb'
standard = REC / '8S9A_A_receptor_h_std.pdb'
original = REC / '8S9A_A_receptor.pdb'
sha = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
before = {p.name: sha(p) for p in [original, amber]}
source = amber.read_bytes().splitlines(keepends=True)
result = []
changes = {}
for line in source:
    updated = line
    if line[:6] in [b'ATOM  ', b'HETATM', b'ANISOU', b'TER   '] and line[17:20] in [b'HID', b'HIE', b'HIP']:
        updated = line[:17] + b'HIS' + line[20:]
        key = (line[21:22].decode(), int(line[22:26]), line[26:27].decode().strip())
        changes[key] = dict(chain=key[0], residue_number=key[1], insertion_code=key[2], from_name=line[17:20].decode(), to_name='HIS')
    result.append(updated)
standard.write_bytes(b''.join(result))
assert len(source) == len(result)
assert all(a[:17] == b[:17] and a[20:] == b[20:] for a,b in zip(source,result))
assert {p.name: sha(p) for p in [original,amber]} == before
atom_lines = lambda data: [s for s in data if s[:6] in [b'ATOM  ',b'HETATM']]
hydrogens = lambda data: sum(s[76:78].strip() == b'H' for s in atom_lines(data))
assert hydrogens(source) == hydrogens(result) == 2092
assert len(atom_lines(source)) == len(atom_lines(result)) == 4186

audit_file=REC/'preparation_audit.json'
audit=json.loads(audit_file.read_text(encoding='utf-8'))
assert [(a['resnum'],a['name']) for a in audit['protonation']['added_heavy_atoms']] == [(868,'OXT')]
audit.pop('missing_atoms_or_loops_built',None)
audit['terminal_atoms_rebuilt']=True
audit['terminal_atoms_rebuilt_details']=[dict(chain='A',residue_number=868,residue_name='ARG',atom_name='OXT')]
audit['missing_loops_rebuilt']=False
initial=audit.get('initial_heavy_atom_preparation',{})
initial.pop('missing_atoms_or_loops_built',None)
initial['terminal_atoms_rebuilt']=False
initial['missing_loops_rebuilt']=False
audit['standard_naming_copy']=dict(input_file=amber.name,output_file=standard.name,method='Only PDB columns 18-20 changed: HID/HIE/HIP to HIS; all other bytes including hydrogens and coordinates preserved.',residue_changes=[changes[k] for k in sorted(changes)],changed_residue_count=len(changes),hydrogen_count=hydrogens(result),atom_count=len(atom_lines(result)),coordinates_unchanged=True,hydrogen_atom_names_and_coordinates_unchanged=True,source_sha256=before[amber.name],output_sha256=sha(standard))
variants=[]
for label,p,naming,ph in [('수소 없음',original,'PDB',''),('AMBER 명명 수소',amber,'AMBER','7.4'),('표준 명명 수소',standard,'HIS residue names; atom names preserved','7.4')]:
    data=p.read_bytes().splitlines()
    variants.append(dict(label=label,file=p.name,naming=naming,pH=ph,atom_count=len(atom_lines(data)),hydrogen_count=hydrogens(data),sha256=sha(p)))
audit['redocking_receptors']=variants
audit['redocking_note']='Comparison manifest only; redocking has not been performed. Both hydrogenated files contain the same proton positions and local heavy-atom optimization. HIS naming alone does not change the protonation state.'
with (REC/'redocking_receptors.csv').open('w',encoding='utf-8-sig',newline='') as f:
    writer=csv.DictWriter(f,fieldnames=list(variants[0])); writer.writeheader(); writer.writerows(variants)
audit['files']={p.name:sha(p) for p in REC.iterdir() if p.is_file() and p.name!='preparation_audit.json'}
audit_file.write_text(json.dumps(audit,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(dict(changed_residues=len(changes),hydrogens=hydrogens(result),original_files_preserved=True,residue_changes=audit['standard_naming_copy']['residue_changes']),ensure_ascii=False))
