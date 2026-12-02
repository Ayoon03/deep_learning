"""Small teaching baseline: not a target-activity or safety model."""
import csv, html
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
E = Path('experiment')

def feat(m):
    return [D.MolWt(m), Crippen.MolLogP(m), L.NumHDonors(m), L.NumHAcceptors(m), D.TPSA(m), L.NumRotatableBonds(m)]
train = list(csv.DictReader(open('delaney-processed.csv', encoding='utf8')))
ms = [Chem.MolFromSmiles(r['smiles']) for r in train]
X = np.array([feat(m) for m in ms])
y = np.array([float(r['measured log solubility in mols per litre']) for r in train])
group = [M.MurckoScaffoldSmiles(mol=m) for m in ms]
tr, te = next(GroupShuffleSplit(n_splits=1, test_size=0.2, random_state=13).split(X, y, group))
model = make_pipeline(StandardScaler(), MLPRegressor(hidden_layer_sizes=(32, 16), early_stopping=True, max_iter=1000, random_state=13))
model.fit(X[tr], y[tr])
mae = mean_absolute_error(y[te], model.predict(X[te]))
