from rdkit import Chem
from rdkit.Chem import AllChem
import numpy as np


# SMILES for n-pentane and chlorine radical
react1_smiles = 'CCCCCO[O]' #react1
react2_smiles = 'N=O' #react2

# Convert SMILES to RDKit molecule objects and add hydrogens
react1_mol = Chem.AddHs(Chem.MolFromSmiles(react1_smiles))
react2_mol = Chem.MolFromSmiles(react2_smiles)


# Generate 3D coordinates for the molecules
AllChem.EmbedMolecule(react1_mol, AllChem.ETKDG())
AllChem.EmbedMolecule(react2_mol, AllChem.ETKDG())

# Obtain the 3D coordinates of the third carbon atom in n-pentane (index 2, 0-based)
conf = react1_mol.GetConformer()
target_atom_position = np.array(conf.GetAtomPosition(6))

# Arbitrary offset which should be calculated based on the desired proximity
offset = np.array([-0.82522, -1.11429, 1.4678])  # offset

# Calculate new position for the chlorine atom and update its coordinates
new_chlorine_position = target_atom_position + offset

# Since Cl is a single atom, modifying the conformer is straightforward
cl_conf = react2_mol.GetConformer()
cl_conf.SetAtomPosition(0, new_chlorine_position)

# If necessary, convert back to an STK molecule or write to a file
# Output the molecules to a file
wd = Chem.SDWriter('output.sdf')
wd.write(react1_mol)
wd.write(react2_mol)
wd.close()
