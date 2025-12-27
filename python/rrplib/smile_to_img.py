"""
In addition to using python functions, molecular diagrams can also be drawn through `ChemDraw` software
"""

from rdkit import Chem
from rdkit.Chem import Draw

smiles = [
'CCOC(=O)c1sc(-c2ccc(OCc3ccccc3)c(C#N)c2)nc1C',
'CCOC(=O)C(Cl)C(C)=O.S=C(N)c1ccc(O)c(C#N)c1',
'CCOC(=O)c1sc(-c2ccc(OC)c(C#N)c2)nc1C',
'CCOC(=O)c1sc(-c2ccc(OC(C)C)c(C#N)c2)nc1C',
'CCOC(=O)c1sc(-c2ccc(OCC)c(C#N)c2)nc1C',
'CCOC(=O)c1sc(-c2ccc(O)c(C=O)c2)nc1C.NO',
'CCOC(=O)c1sc(-c2ccc(OCOC)c(C#N)c2)nc1C',
'CCOC(=O)c1sc(-c2ccc(O)c(I)c2)nc1C.C(#N)[Cu]',
'CCOC(=O)c1sc(-c2ccc(O)c(I)c2)nc1C.C(#N)[Cu]C#N',
'CCOC(=O)c1sc(-c2ccc(O)c(C=O)c2)nc1C.N',
]

output_dir = 'PATH_TO_IMG'
for j,smile in enumerate(smiles):
    mol = Chem.MolFromSmiles(smile)
    if mol is None:
        print('Route {} is invalid'.format(j+1))
        continue
    else:
        canonical_smi = Chem.MolToSmiles(mol)
        canonical_mol = Chem.MolFromSmiles(canonical_smi)
        Draw.MolToFile(canonical_mol, output_dir + "/num_{}.png".format(j+1), size=(600, 600), imageType='png', dpi=1200)

