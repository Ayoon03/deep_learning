"""Run in repository root: python screen.py path/to/chembl_37_id_smiles.zip"""
import csv, hashlib, heapq, io, sys, zipfile, html
from pathlib import Path
from rdkit import Chem, rdBase
from rdkit.Chem import Descriptors as D, Crippen, Lipinski as L, Draw
from rdkit.Chem.Scaffolds import MurckoScaffold as M
out=Path('experiment'); out.mkdir(exist_ok=True)
def save(name, rows):
    with (out/name).open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0]); w.writeheader(); w.writerows(rows)
with zipfile.ZipFile(sys.argv[1]) as z, z.open('chembl_37_id_smiles.txt') as f:
    reader=csv.DictReader(io.TextIOWrapper(f,encoding='utf-8'),delimiter='\t'); total=0
    def ranked():
        global total
        for r in reader:
            total+=1; yield hashlib.sha256(('w13:'+r['chembl_id']).encode()).digest(),r['chembl_id'],r['smiles']
    sample=heapq.nsmallest(512,ranked())
seen=set(); scaff=set(); rows=[]; chosen=[]; counts=[total,len(sample),0,0,0]
for _,cid,s in sample:
    r=dict(id=cid,smiles=s,MW='',cLogP='',HBD='',HBA='',violations='',scaffold='',status='invalid');rows.append(r)
    m=Chem.MolFromSmiles(s)
    if m is None or not m.GetNumHeavyAtoms():continue
    key=Chem.MolToSmiles(m)
    if key in seen:r['status']='duplicate';continue
    seen.add(key);counts[2]+=1
    mw,lp,hbd,hba=D.MolWt(m),Crippen.MolLogP(m),L.NumHDonors(m),L.NumHAcceptors(m);v=sum([mw>500,lp>5,hbd>5,hba>10]);r.update(MW=round(mw,2),cLogP=round(lp,2),HBD=hbd,HBA=hba,violations=v,status='Ro5')
    if v>1:continue
    counts[3]+=1; sc=M.MurckoScaffoldSmiles(mol=m) or '(acyclic)';r['scaffold']=sc
    if sc in scaff:r['status']='same scaffold';continue
    scaff.add(sc);r['status']='representative';chosen.append((m,cid));counts[4]+=1
save('audit.csv',rows); stages=['배포 파일 전체 행','고정 해시 표본','유효·고유 구조','Ro5 위반 ≤ 1','골격별 대표'];save('counts.csv',[dict(stage=s,n=n) for s,n in zip(stages,counts)])
img=Draw.MolsToGridImage([m for m,c in chosen[:3]],legends=[c for m,c in chosen[:3]],subImgSize=(245,155),molsPerRow=3);img.save(out/'structures.png')
style='body{font:22px Malgun Gothic, sans-serif;color:#142f47;background:#f5f8fa;margin:40px}h1{font-size:34px}b{color:#008577}section{background:white;padding:12px 20px;margin:8px 0;border-left:6px solid #008577} small{color:#476070}'
(out/'check.html').write_text('<meta charset=utf-8><style>'+style+'</style><small>W13 / LOCAL RUN · RDKit '+rdBase.rdkitVersion+'</small><h1>후보 수 감사표</h1>'+''.join(f'<section>{s}　<b>{n:,}</b></section>' for s,n in zip(stages,counts))+'<p>골격 대표 중 첫 3개 · 약효 순위가 아님</p><img src=structures.png>',encoding='utf8');print(list(zip(stages,counts)))
