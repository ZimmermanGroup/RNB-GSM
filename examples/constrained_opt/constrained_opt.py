from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit.Chem.rdmolfiles import MolToXYZBlock

from ase.constraints import FixInternals
from ase.optimize import BFGS

from atmospheric_reactions.PlaceReacts import place_molecules
from atmospheric_reactions.gsm import stk_se_gsm
from atmospheric_reactions.utils import (
    load_stk_mol,
    load_stk_mol_list,
    stk_mol_to_ase_atoms,
)
from xtb.ase.calculator import XTB

react1_smiles = "CCCCCO[O]"  # react1
react2_smiles = "N=O"  # react2

# Convert SMILES to RDKit molecule objects and add hydrogens
react1_mol = Chem.AddHs(Chem.MolFromSmiles(react1_smiles))
react2_mol = Chem.MolFromSmiles(react2_smiles)

# Generate 3D coordinates for the molecules
AllChem.EmbedMolecule(react1_mol, AllChem.ETKDG())
AllChem.EmbedMolecule(react2_mol, AllChem.ETKDG())

index1 = 6
index2 = 0  # 7th
desired_distance = 3  # Desired distance between centroids in Angstroms
place_molecules(react1_mol, index1, react2_mol, index2, desired_distance)

bond1 = [3.0, [6, 18]]
# angle_indices1 = [2, 3, 4]
# dihedral_indices1 = [2, 3, 4, 5]
# bondcombo_indices1 = [[6, 7, 1.0], [8, 9, -1.0]]
# angle1 = [atoms.get_angle(*angle_indices1), angle_indices1]
# dihedral1 = [atoms.get_dihedral(*dihedral_indices1), dihedral_indices1]
# bondcombo1 = [0.0, bondcombo_indices1]
c = FixInternals(
    bonds=[bond1],
    # angles_deg=[angle1],
    # dihedrals_deg=[dihedral1],
    # bondcombos=[bondcombo1],
)
stk_mol = load_stk_mol("molecules_at_distance.xyz")
ase_atoms = stk_mol_to_ase_atoms(stk_mol)
ase_atoms.set_constraint(c)
ase_atoms.calc = XTB()

optimizer = BFGS(ase_atoms)
optimizer.run(steps=50)
stk_mol = stk_mol.with_position_matrix(optimizer.atoms.get_positions())
with open("opt.xyz", "w") as file:
    rdkit_mol = stk_mol.to_rdkit_mol()
    file.write(MolToXYZBlock(rdkit_mol))

driving_coordinates = [("ADD", 7, 19), ("BREAK", 7, 6)]
stk_se_gsm(stk_mol, driving_coordinates=driving_coordinates, ase_calculator=XTB())

stk_mol_trajectory = load_stk_mol_list("scratch/opt_converged.xyz")
