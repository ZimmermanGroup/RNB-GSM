from rdkit import Chem
from rdkit.Chem import AllChem
import numpy as np
from rdkit.Geometry import Point3D

# Function to calculate the centroid of a molecule
def calculate_centroid(mol):
    conformer = mol.GetConformer()
    num_atoms = mol.GetNumAtoms()
    pos_sum = np.array([0.0, 0.0, 0.0])
    for i in range(num_atoms):
        pos = conformer.GetAtomPosition(i)
        pos_sum += np.array([pos.x, pos.y, pos.z])
    centroid = pos_sum / num_atoms
    return Point3D(centroid[0], centroid[1], centroid[2])

def translate_molecule(mol, translation_vector):
    conformer = mol.GetConformer()
    num_atoms = mol.GetNumAtoms()
    for i in range(num_atoms):
        pos = conformer.GetAtomPosition(i)
        new_pos = Point3D(pos.x + translation_vector[0], pos.y + translation_vector[1], pos.z + translation_vector[2])
        conformer.SetAtomPosition(i, new_pos)
    return mol

def distance_between_points(p1, p2):
    return np.linalg.norm(np.array([p1.x, p1.y, p1.z]) - np.array([p2.x, p2.y, p2.z]))

def save_as_xyz(molecule, file_name):
    conf = molecule.GetConformer()
    num_atoms = molecule.GetNumAtoms()
    
    with open(file_name, 'w') as f:
        f.write(f"{num_atoms}\n\n")  # XYZ format: number of atoms, followed by a blank line
        for atom_idx in range(num_atoms):
            pos = conf.GetAtomPosition(atom_idx)
            atom_symbol = molecule.GetAtomWithIdx(atom_idx).GetSymbol()
            f.write(f"{atom_symbol} {pos.x:.4f} {pos.y:.4f} {pos.z:.4f}\n")

# Function to place two molecules at a desired distance
def place_molecules(mol1, index1 , mol2, index2, distance):
    # Calculate centroids
    conf1 = mol1.GetConformer() 
    conf2=mol2.GetConformer()

    target_atom_position=conf1.GetAtomPosition(index1)
    
    attack_atom_position=conf2.GetAtomPosition(index2)
    
    centroid2 = calculate_centroid(mol2)

    # Direction vector (normalized) from centroid1 to centroid2
    #direction = np.array([attack_atom_position.x - target_atom_position.x, attack_atom_position.y - target_atom_position.y, attack_atom_position.z - target_atom_position.z])
    direction=np.array([0.83,1.12,-1.47])
    norm_direction = direction / np.linalg.norm(direction)

    # Desired new centroid position for mol2
    new_centroid2 = np.array([target_atom_position.x + norm_direction[0] * distance,
                              target_atom_position.y + norm_direction[1] * distance,
                              target_atom_position.z + norm_direction[2] * distance])

    # Translation vector
    translation_vector = new_centroid2 - np.array([attack_atom_position.x, attack_atom_position.y, attack_atom_position.z])

    # Translate mol2
    mol2 = translate_molecule(mol2, translation_vector)

    mol3=Chem.CombineMols(mol1,mol2)
    mol3=Chem.AddHs(mol3)
    AllChem.EmbedMolecule(mol3)


    # Combine molecule coordinates
    all_atoms = []
    for mol in [mol1, mol2]:
        conformer = mol.GetConformer()
        num_atoms = mol.GetNumAtoms()
        for i in range(num_atoms):
            pos = conformer.GetAtomPosition(i)
            atom_symbol = mol.GetAtomWithIdx(i).GetSymbol()
            all_atoms.append(f"{atom_symbol} {pos.x:.3f} {pos.y:.3f} {pos.z:.3f}")

    # Write to XYZ file
    #with open('molecules_at_distance.xyz', 'w') as f:
     #   f.write(f"{len(all_atoms)}\n\n")  # Number of atoms
      #  for atom_str in all_atoms:
       #     f.write(f"{atom_str}\n")
    
    save_as_xyz(mol3, "mol3.xyz")
    #print("XYZ file written successfully as 'molecules_at_distance.xyz'")

# SMILES for n-pentane and chlorine radical
react1_smiles = 'CCCCCO[O]' #react1
react2_smiles = 'N=O' #react2

# Convert SMILES to RDKit molecule objects and add hydrogens
react1_mol = Chem.MolFromSmiles(react1_smiles)
react2_mol = Chem.MolFromSmiles(react2_smiles)


# Generate 3D coordinates for the molecules
AllChem.EmbedMolecule(react1_mol, AllChem.ETKDG())
AllChem.EmbedMolecule(react2_mol, AllChem.ETKDG())

index1=6 
index2=0#7th atom
desired_distance = 3 # Desired distance between centroids in Angstroms
place_molecules(react1_mol, index1, react2_mol, index2,desired_distance)