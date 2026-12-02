"""Small teaching baseline: not a target-activity or safety model."""
import csv,html
from pathlib import Path
import numpy as np
from rdkit import Chem
from rdkit.Chem import Descriptors as D, Crippen, Lipinski as L
from rdkit.Chem.Scaffolds import MurckoScaffold as M
from sklearn.model_selection import GroupShuffleSplit
from sklearn.neural_network import MLPRegressor
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.metrics import mean_absolute_error
E=Path('experiment')
def feat(m):return [D.MolWt(m),Crippen.MolLogP(m),L.NumHDonors(m),L.NumHAcceptors(m),D.TPSA(m),L.NumRotatableBonds(m)]
train=list(csv.DictReader(open('delaney-processed.csv',encoding='utf8')));ms=[Chem.MolFromSmiles(r['smiles']) for r in train]; X=np.array([feat(m) for m in ms]); y=np.array([float(r['measured log solubility in mols per litre']) for r in train]); group=[M.MurckoScaffoldSmiles(mol=m) for m in ms]; tr,te=next(GroupShuffleSplit(n_splits=1,test_size=.2,random_state=13).split(X,y,group));model=make_pipeline(StandardScaler(),MLPRegressor(hidden_layer_sizes=(32,16),early_stopping=True,max_iter=1000,random_state=13));model.fit(X[tr],y[tr]);mae=mean_absolute_error(y[te],model.predict(X[te]));rows=[r for r in csv.DictReader(open(E/'audit.csv',encoding='utf-8-sig')) if r['status']=='representative'];pred=model.predict([feat(Chem.MolFromSmiles(r['smiles'])) for r in rows]); tab=sorted(zip(rows,pred),key=lambda t:-t[1]);
with open(E/'solubility.csv','w',newline='',encoding='utf-8-sig') as f:
 w=csv.writer(f);w.writerow(['id','smiles','pred_logS','keep_logS_ge_neg4']);w.writerows((r['id'],r['smiles'],float(p),int(p>=-4)) for r,p in tab)
metrics=f'train {len(tr)} · held-out {len(te)} · MAE {mae:.2f} log 단위'; n=int(sum(pred>=-4));(E/'model.html').write_text('<meta charset=utf-8><style>body{font:22px Malgun Gothic;margin:35px;color:#183849}h1{font-size:32px}td,th{padding:9px 24px;border-bottom:1px solid #ccc}b{color:teal}</style><small>EXPERIMENT / solubility.csv</small><h1>용해도 예측으로 남긴 후보</h1><p>'+metrics+f'</p><p>골격 대표 {len(rows)}개 → 예측 logS ≥ −4: <b>{n}개</b></p><table><tr><th>후보 ID</th><th>예측 logS</th><th>기준 통과</th></tr>'+''.join(f'<tr><td>{r["id"]}</td><td>{p:.2f}</td><td>{"예" if p>=-4 else "아니오"}</td></tr>' for r,p in (tab[:2]+tab[-2:]))+'</table><p>상위·하위 각 2개 발췌 / 표의 값은 실험 측정값이 아닙니다.</p>',encoding='utf8');print(metrics,n)
