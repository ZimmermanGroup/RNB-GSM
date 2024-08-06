import numpy as np
from rdkit import Chem
from rdkit.Chem import rdMolTransforms
from rdkit.Chem import AllChem
from rdkit.Geometry import Point3D

# Function to calculate distance between two points
def distance_between_points(p1, p2):
    return np.linalg.norm([p1.x - p2.x, p1.y - p2.y, p1.z - p2.z])

# Function to translate molecule to a new position
def translate_molecule(molecule, translation_vector, start_idx):
    conformer = molecule.GetConformer()
    for atom_idx in range(start_idx, conformer.GetNumAtoms()):
        pos = conformer.GetAtomPosition(atom_idx)
        new_pos = Point3D(pos.x + translation_vector[0], pos.y + translation_vector[1], pos.z + translation_vector[2])
        conformer.SetAtomPosition(atom_idx, new_pos)
    return molecule

# Main function to combine and align molecules
def combine_and_align_molecules(mol1, mol2, specific_atom_pair_distance):
    # Combine molecules

    AllChem.EmbedMolecule(mol1)
    AllChem.EmbedMolecule(mol2)
    AllChem.UFFOptimizeMolecule(mol1)
    AllChem.UFFOptimizeMolecule(mol2)

    centroid1=rdMolTransforms.ComputeCentroid(mol1.GetConformer())
    centroid2=rdMolTransforms.ComputeCentroid(mol2.GetConformer())

    current_offset=(centroid1-centroid2)
    offset_norm = np.linalg.norm(current_offset)
    norm_direction = current_offset / offset_norm
    offset = -1*(specific_atom_pair_distance - offset_norm) * norm_direction

    combined_mol = Chem.CombineMols(mol1, mol2, Point3D(offset[0],offset[1],offset[2]))
  
    AllChem.EmbedMolecule(combined_mol)
    AllChem.UFFOptimizeMolecule(combined_mol)
    
    conf = combined_mol.GetConformer()
    
    atom1_idx = mol1.GetNumAtoms() - 1  # Index of the last atom in mol1
    atom2_idx = mol1.GetNumAtoms()      # Index of the first atom in mol2 after combination

    # Position of the specific atoms
    pos1 = conf.GetAtomPosition(atom1_idx)
    pos2 = conf.GetAtomPosition(atom2_idx)

    # Calculate initial translation vector to match distances
    direction = np.array([pos2.x - pos1.x, pos2.y - pos1.y, pos2.z - pos1.z])
    current_distance = np.linalg.norm(direction)
    norm_direction = direction / current_distance
    translation_vector = (specific_atom_pair_distance - current_distance) * norm_direction

    #Translate molecule 2
    #combined_mol = translate_molecule(combined_mol, translation_vector, mol1.GetNumAtoms())

    #AllChem.UFFOptimizeMolecule(combined_mol)

    return combined_mol

# Function to save molecule as XYZ file
def save_as_xyz(molecule, file_name):
    conf = molecule.GetConformer()
    num_atoms = molecule.GetNumAtoms()
    
    with open(file_name, 'w') as f:
        f.write(f"{num_atoms}\n\n")  # XYZ format: number of atoms, followed by a blank line
        for atom_idx in range(num_atoms):
            pos = conf.GetAtomPosition(atom_idx)
            atom_symbol = molecule.GetAtomWithIdx(atom_idx).GetSymbol()
            f.write(f"{atom_symbol} {pos.x:.4f} {pos.y:.4f} {pos.z:.4f}\n")

# Load molecules from SMILES
mol1 = Chem.MolFromSmiles('CCO[O]')  # Example molecule 1
mol2 = Chem.MolFromSmiles('N=O')  # Example molecule 2

# Generate 3D conformations and optimize
mol1 = Chem.AddHs(mol1)
AllChem.EmbedMolecule(mol1)
AllChem.UFFOptimizeMolecule(mol1)

AllChem.EmbedMolecule(mol2)
AllChem.UFFOptimizeMolecule(mol2)

# Desired distance between the specific atoms
specific_distance = 5 # Set to the desired distance

# Perform combination and custom alignment
combined_mol = combine_and_align_molecules(mol1, mol2, specific_distance)

# Save the combined and aligned molecule to a .mol file for visualization
Chem.MolToMolFile(combined_mol, 'combined_aligned_molecule.mol')
print("Combined and aligned molecule written successfully as 'combined_aligned_molecule.mol'")

# Save the combined and aligned molecule as an XYZ file
save_as_xyz(combined_mol, 'combined_aligned_molecule.xyz')
print("Combined and aligned molecule written successfully as 'combined_aligned_molecule.xyz'")