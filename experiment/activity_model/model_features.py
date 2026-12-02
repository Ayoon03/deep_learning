"""Shared structure normalization and explicitly versioned model features."""
import numpy as np
from rdkit import Chem, DataStructs
from rdkit.Chem import Descriptors, rdFingerprintGenerator
from rdkit.Chem.Scaffolds import MurckoScaffold
from rdkit.Chem.MolStandardize import rdMolStandardize

DESCRIPTORS = ['MolWt','MolLogP','TPSA','NumHDonors','NumHAcceptors',
               'NumRotatableBonds','RingCount','NumAromaticRings',
               'NumAliphaticRings','FractionCSP3','HeavyAtomCount',
               'NHOHCount','NOCount','NumHeteroatoms','LabuteASA','BalabanJ']
GENERATOR = rdFingerprintGenerator.GetMorganGenerator(radius=2,fpSize=2048,includeChirality=True)

def normalize(mol):
    if isinstance(mol,str): mol=Chem.MolFromSmiles(mol)
    mol=rdMolStandardize.Uncharger().uncharge(rdMolStandardize.FragmentParent(mol))
    Chem.SanitizeMol(mol)
    return Chem.MolToSmiles(mol,isomericSmiles=True)

def no_isotope_stereo(smiles):
    mol=Chem.MolFromSmiles(smiles)
    for a in mol.GetAtoms(): a.SetIsotope(0)
    Chem.RemoveStereochemistry(mol)
    mol=Chem.RemoveHs(mol)
    return Chem.MolToSmiles(mol,isomericSmiles=False)

def scaffold(smiles):
    # Isotope and stereochemical variants must not cross the split boundary.
    return MurckoScaffold.MurckoScaffoldSmiles(smiles=no_isotope_stereo(smiles),includeChirality=False)

def features(smiles_list):
    out=[]
    for smiles in smiles_list:
        mol=Chem.MolFromSmiles(smiles)
        fp=np.zeros(2048,dtype=np.float32)
        DataStructs.ConvertToNumpyArray(GENERATOR.GetFingerprint(mol),fp)
        props=np.array([getattr(Descriptors,d)(mol) for d in DESCRIPTORS],dtype=np.float32)
        out.append(np.concatenate([fp,props]))
    arr=np.asarray(out,dtype=np.float32)
    assert np.isfinite(arr).all()
    return arr
