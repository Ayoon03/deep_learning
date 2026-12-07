"""Frozen TYK2 scoring, using the original RDKit feature environment. No fitting.

REINVENT ExternalProcess interface: newline SMILES stdin -> one JSON stdout.
Run with C:/Python314/python.exe (RDKit 2026.03.6).
"""
from pathlib import Path
import json
import os
import sys
import numpy as np
from rdkit import Chem, DataStructs, RDLogger, rdBase
from rdkit.Chem import Descriptors, FilterCatalog
from rdkit.Contrib.SA_Score import sascorer

BASE = Path(__file__).resolve().parent
PROJECT = BASE.parent.parent
sys.path.insert(0, str(PROJECT / 'experiment/activity_model'))
from model_features import normalize, features, scaffold
from analyze_candidates import METALS, SIMPLE_INORGANIC_CARBON

RDLogger.DisableLog('rdApp.*')
PRODUCTION = PROJECT / 'experiment/activity_model/enhancement/production'
_NET = None
_SCALER = None
_CATALOG = None


def source_is_organic(raw):
    mol = Chem.MolFromSmiles(str(raw))
    if mol is None or not mol.GetNumHeavyAtoms():
        return False
    elements = {a.GetAtomicNum() for a in mol.GetAtoms()}
    if elements & METALS or 0 in elements:
        return False
    parent = normalize(mol)
    parent_mol = Chem.MolFromSmiles(parent)
    return any(a.GetAtomicNum() == 6 for a in parent_mol.GetAtoms()) and parent not in SIMPLE_INORGANIC_CARBON


def load():
    global _NET, _SCALER, _CATALOG
    if _NET is None:
        import torch
        from enhancement_gpu import network
        torch.set_num_threads(4)
        c = torch.load(PRODUCTION / 'jh2_mixed_classifier_MLP.pt', map_location='cpu', weights_only=True)
        _NET = network(c['input_dim']).eval()
        _NET.load_state_dict(c['state_dict'])
        for p in _NET.parameters():
            p.requires_grad_(False)
        _SCALER = json.loads((PRODUCTION / 'jh2_mixed_classifier_scaler.json').read_text())
        params = FilterCatalog.FilterCatalogParams()
        params.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.PAINS)
        _CATALOG = FilterCatalog.FilterCatalog(params)
        assert _CATALOG.GetNumEntries() == 480
    return _NET, _SCALER, _CATALOG


def score_many(smiles_list):
    import torch
    net, sc, catalog = load()
    result = []
    good = []
    normalized = []
    for raw in smiles_list:
        row = dict(raw_smiles=str(raw), status='error', error='', smiles='',
                   jh2_mixed_classifier_score=0.0, ro5_violations=None,
                   ro5_desirability=0.0, pains_free=0.0, PAINS_patterns=[],
                   sa_score=None, sa_desirability=0.0, reward=0.0, keep_organic=False)
        try:
            src = Chem.MolFromSmiles(raw)
            if src is None or src.GetNumHeavyAtoms() == 0:
                raise ValueError('invalid_or_empty_SMILES')
            smi = normalize(src)
            mol = Chem.MolFromSmiles(smi)
            elements = {a.GetAtomicNum() for a in src.GetAtoms()}
            organic = not (elements & METALS) and 0 not in elements and any(a.GetAtomicNum() == 6 for a in mol.GetAtoms()) and smi not in SIMPLE_INORGANIC_CARBON
            mw = Descriptors.MolWt(mol)
            logp = Descriptors.MolLogP(mol)
            hbd = Descriptors.NumHDonors(mol)
            hba = Descriptors.NumHAcceptors(mol)
            violations = sum([mw > 500, logp > 5, hbd > 5, hba > 10])
            pains = sorted({m.GetDescription() for m in catalog.GetMatches(mol)})
            sa = float(sascorer.calculateScore(mol))
            row.update(status='ok', smiles=smi, keep_organic=bool(organic),
                       MW=mw, cLogP=logp, HBD=hbd, HBA=hba,
                       heavy_atoms=mol.GetNumHeavyAtoms(), scaffold=scaffold(smi),
                       ro5_violations=violations, ro5_desirability=1.0/(1.0+violations),
                       pains_free=float(not pains), PAINS_patterns=pains, sa_score=sa,
                       sa_desirability=float(np.clip((10.0-sa)/9.0, 0.0, 1.0)))
            good.append(len(result))
            normalized.append(smi)
        except Exception as exc:
            row['error'] = type(exc).__name__ + ': ' + str(exc)
        result.append(row)
    if good:
        # Same descriptor-first order and float32 StandardScaler rounding as production.
        try:
            raw = features(normalized)
        except Exception:
            surviving=[]; arrays=[]
            for ix, smi in zip(good, normalized):
                try:
                    arrays.append(features([smi])[0]); surviving.append(ix)
                except Exception as exc:
                    result[ix].update(status='error',error='feature_error: '+str(exc))
            good=surviving
            if not good:
                return result
            raw=np.stack(arrays)
        props = raw[:, 2048:].copy()
        props -= np.asarray(sc['mean'], dtype=np.float64)
        props /= np.asarray(sc['scale'], dtype=np.float64)
        x = np.concatenate([props, raw[:, :2048]], axis=1).astype(np.float32)
        with torch.inference_mode():
            pred = torch.sigmoid(net(torch.from_numpy(x)).squeeze(1)).numpy()
        for ix, value in zip(good, pred):
            row = result[ix]
            row['jh2_mixed_classifier_score'] = float(value)
            row['reward'] = float((value * row['ro5_desirability'] * row['pains_free'] * row['sa_desirability']) ** .25)
    return result


def main():
    smi = [line.strip() for line in sys.stdin if line.strip()]
    rows = score_many(smi)
    payload = {
        'activity': [r['jh2_mixed_classifier_score'] for r in rows],
        'ro5': [r['ro5_desirability'] for r in rows],
        'pains_free': [r['pains_free'] for r in rows],
        'sa_desirability': [r['sa_desirability'] for r in rows],
    }
    print(json.dumps({'version': 1, 'payload': payload}, allow_nan=False), flush=True)


if __name__ == '__main__':
    main()
