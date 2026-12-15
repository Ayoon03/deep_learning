from rdkit import Chem
from rdkit.Chem import Descriptors, AllChem, DataStructs, rdMolDescriptors
from rdkit.Chem.Scaffolds import MurckoScaffold
from rdkit import RDLogger
RDLogger.DisableLog('rdApp.*')
import csv, itertools, os

# 이 스크립트가 있는 폴더를 기준으로 한다. 저장소를 어디에 두든 그대로 동작한다.
HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(HERE, 'final_candidates_5.csv')
GROUPS=[('아제티딘','C1CNC1'),('피롤리딘','C1CCNC1'),('피페리딘','C1CCNCC1'),
        ('피페라진','C1CNCCN1'),('모르폴린','C1COCCN1'),('피리미딘','c1cncnc1'),
        ('피리딘','c1ccncc1'),('벤젠고리','c1ccccc1'),('트리아졸','c1nncn1'),
        ('1차 카복사마이드','[CX3](=O)[NX3H2]'),('2차/3차 아마이드','[CX3](=O)[NX3;H1,H0]'),
        ('설폰아마이드','[SX4](=O)(=O)[NX3]'),('설포닐','[SX4](=O)(=O)'),
        ('구아니딘','[NX3][CX3]=[NX2]'),('방향족 아민(아닐린)','[NX3;H1,H2][c]'),
        ('염기성 지방족 아민','[NX3;H1,H2;!$(NC=O);!$(NS=O);!$(N[a])][CX4]'),
        ('카보닐','[CX3]=O'),('에터','[OD2]([#6])[#6]')]

rows=list(csv.DictReader(open(SRC,encoding='utf-8-sig')))
mols={r['candidate_label']:Chem.MolFromSmiles(r['model_smiles']) for r in rows}
fps={k:AllChem.GetMorganFingerprintAsBitVect(v,2,2048) for k,v in mols.items()}

out=[]
for r in rows:
    lab=r['candidate_label']; m=mols[lab]; ri=m.GetRingInfo()
    hits=[n for n,s in GROUPS if m.HasSubstructMatch(Chem.MolFromSmarts(s))]
    sims={o:DataStructs.TanimotoSimilarity(fps[lab],fps[o]) for o in mols if o!=lab}
    near=max(sims,key=sims.get)
    out.append({
      'candidate_label':lab,'chembl_id':r.get('chembl_id',''),
      'molecular_weight':round(Descriptors.MolWt(m),2),
      'heavy_atoms':m.GetNumHeavyAtoms(),
      'ring_count':ri.NumRings(),
      'ring_sizes':'|'.join(str(len(a)) for a in sorted(ri.AtomRings(),key=len)),
      'aromatic_rings':rdMolDescriptors.CalcNumAromaticRings(m),
      'HBD':rdMolDescriptors.CalcNumHBD(m),'HBA':rdMolDescriptors.CalcNumHBA(m),
      'TPSA':round(Descriptors.TPSA(m),2),'cLogP':round(Descriptors.MolLogP(m),3),
      'rotatable_bonds':rdMolDescriptors.CalcNumRotatableBonds(m),
      'functional_groups_detected':'; '.join(hits),
      'murcko_scaffold':MurckoScaffold.MurckoScaffoldSmiles(mol=m),
      'nearest_finalist':near,'nearest_finalist_tanimoto':round(sims[near],4),
      'max_tanimoto_to_other_finalists':round(max(sims.values()),4),
      'model_smiles':r['model_smiles'],
    })

cols=list(out[0])
with open(os.path.join(HERE,'structure_features.csv'),'w',newline='',encoding='utf-8') as f:
    w=csv.DictWriter(f,fieldnames=cols); w.writeheader(); w.writerows(out)

with open(os.path.join(HERE,'pairwise_tanimoto.csv'),'w',newline='',encoding='utf-8') as f:
    w=csv.writer(f); w.writerow(['candidate_a','candidate_b','morgan_r2_2048_tanimoto'])
    for a,b in itertools.combinations(mols,2):
        w.writerow([a,b,round(DataStructs.TanimotoSimilarity(fps[a],fps[b]),4)])

print('structure_features.csv / pairwise_tanimoto.csv 생성')
for o in out:
    print(f"  {o['candidate_label']}  MW {o['molecular_weight']}  고리 {o['ring_sizes']}  최근접 {o['nearest_finalist']} {o['nearest_finalist_tanimoto']}")
    print(f"        {o['functional_groups_detected']}")
