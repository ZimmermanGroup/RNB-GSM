from rdkit import Chem
from rdkit.Chem import AllChem, rdMolTransforms, rdMolAlign
import numpy as np
from rdkit.Geometry import Point3D
from rdkit.Chem.rdmolfiles import MolToXYZBlock
from atmospheric_reactions.findNeighbour import getFirstNeighbour



def transform_and_rotate(smaller_mol, target_vector, origin, index2_smaller, index_ref_smaller):
    # Ensure the smaller molecule has 3D coordinates
    AllChem.EmbedMolecule(smaller_mol)
    AllChem.UFFOptimizeMolecule(smaller_mol)
    conf = smaller_mol.GetConformer()

    # Calculate reference vector in the smaller molecule
    pos2 = np.array(conf.GetAtomPosition(index2_smaller))
    pos_ref = np.array(conf.GetAtomPosition(index_ref_smaller))
    ref_vector = pos_ref-pos2
    ref_vector /= np.linalg.norm(ref_vector)

    # Align the smaller molecule along the target vector
    target_vector /= np.linalg.norm(target_vector)
    
    v = np.cross(ref_vector, target_vector)
    s = np.linalg.norm(v)
    c = np.dot(ref_vector, target_vector)
    
    if s != 0:  # Avoid division by zero for collinear vectors
        skew_sym_matrix = np.array([[0, -v[2], v[1]], [v[2], 0, -v[0]], [-v[1], v[0], 0]])
        rotation_matrix = np.eye(3) + skew_sym_matrix + np.dot(skew_sym_matrix, skew_sym_matrix) * ((1 - c)/(s ** 2))
    else:
        rotation_matrix = np.eye(3) if c > 0 else -np.eye(3)  # If vectors are collinear
    rotation_matrix_4x4 = np.eye(4)
    rotation_matrix_4x4[:3, :3] = rotation_matrix

    # Apply rotation
    for i in range(conf.GetNumAtoms()):
        pos = np.array(conf.GetAtomPosition(i))
        new_pos = np.dot(rotation_matrix_4x4, np.append(pos, 1))[:3]
        conf.SetAtomPosition(i, new_pos)
    
    return smaller_mol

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

# Function to place two molecules at a desired distance
def place_molecules(mol1, index1 , mol2, index2, distance, offset):
    # Calculate centroids
    
    conf1 =mol1.GetConformer() 
    conf2=mol2.GetConformer()

    target_atom_position=conf1.GetAtomPosition(index1)
    
    attcOIndex=getFirstNeighbour(mol1,index=index1,target_atom='O')
    attcOPos=conf1.GetAtomPosition(attcOIndex)
    carbonIndex=getFirstNeighbour(mol1,index=attcOIndex,target_atom='C')
    carbonPos=conf1.GetAtomPosition(carbonIndex)
    AB=np.array([target_atom_position.x-attcOPos.x,target_atom_position.y-attcOPos.y,target_atom_position.z-attcOPos.z])
    AC=np.array([carbonPos.x-attcOPos.x,carbonPos.y-attcOPos.y,carbonPos.z-attcOPos.z])

    crossVec=np.cross(AC,AB)
    direction=-AC

    attack_atom_position=conf2.GetAtomPosition(index2)
    
    centroid2 = calculate_centroid(mol2)

    #Direction vector (normalized) from centroid1 to centroid2
    #direction = np.array([attack_atom_position.x - target_atom_position.x, attack_atom_position.y - target_atom_position.y, attack_atom_position.z - target_atom_position.z])
    # direction=np.array(offset)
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
    with open('molecules_at_distance.xyz', 'w') as f:
        f.write(f"{len(all_atoms)}\n\n")  # Number of atoms
        for atom_str in all_atoms:
            f.write(f"{atom_str}\n")

    print("XYZ file written successfully as 'molecules_at_distance.xyz'")

    return mol3



def place_molecules_vec(mol1, index1 , mol2, index2, distance, neighbor):
    # Calculate centroids
    conf1 = mol1.GetConformer() 
    conf2=mol2.GetConformer()

    target_atom_position=conf1.GetAtomPosition(index1)
    
    attack_atom_position=conf2.GetAtomPosition(index2)
    
    centroid2 = calculate_centroid(mol2)

    hIndex=getFirstNeighbour(mol1,index=index1,target_atom=neighbor)
    if hIndex==-1:
        print("Hydrogen not found in the neighbour check Index of attack")
    hPosition=conf1.GetAtomPosition(hIndex)

    # Direction vector (normalized) from centroid1 to centroid2
    #direction = np.array([target_atom_position.x-hPosition.x ,target_atom_position.y- hPosition.y ,target_atom_position.z- hPosition.z])
    direction = np.array([hPosition.x-target_atom_position.x ,hPosition.y-target_atom_position.y ,hPosition.z-target_atom_position.z])
    #direction=np.array(offset)
    norm_direction = direction / np.linalg.norm(direction)

    # Desired new centroid position for mol2
    new_centroid2 = np.array([hPosition.x + norm_direction[0] * distance,
                              hPosition.y + norm_direction[1] * distance,
                              hPosition.z + norm_direction[2] * distance])

    # Translation vector
    translation_vector = new_centroid2 - np.array([attack_atom_position.x, attack_atom_position.y, attack_atom_position.z])

    # Translate mol2
    mol2 = translate_molecule(mol2, translation_vector)

    mol3=Chem.CombineMols(mol1,mol2)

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
    with open('molecules_at_distance.xyz', 'w') as f:
        f.write(f"{len(all_atoms)}\n\n")  # Number of atoms
        for atom_str in all_atoms:
            f.write(f"{atom_str}\n")

    print("XYZ file written successfully as 'molecules_at_distance.xyz'")

    return mol3, hIndex

def place_molecules_rad(mol1, index1 , mol2, index2, distance):
    # Calculate centroids
    conf1 = mol1.GetConformer() 
    conf2=mol2.GetConformer()

    target_atom_position=conf1.GetAtomPosition(index1)
    radical_carbon = mol1.GetAtomWithIdx(index1)
    
    attack_atom_position=conf2.GetAtomPosition(index2)
    
    centroid2 = calculate_centroid(mol2)

    attached_atoms = [neighbor for neighbor in radical_carbon.GetNeighbors()]
    # attached_atoms=[]
    # for neighbor in radical_carbon.GetNeighbors():
    #     if neighbor.GetAtomicNum() == 1 or neighbor.GetAtomicNum() == 7 or neighbor.GetAtomicNum() == 6 or neighbor.GetAtomicNum() == 8:
    #         attached_atoms.append(neighbor.GetIdx())
    print(len(attached_atoms))
    attached_positions = [conf1.GetAtomPosition(atom.GetIdx()) for atom in attached_atoms]
    radical_carbon_pos = np.array([target_atom_position.x, target_atom_position.y, target_atom_position.z])
    attached_positions = np.array([[pos.x, pos.y, pos.z] for pos in attached_positions])
    print(attached_positions)


    # Calculate vectors AB and AC from the positions of the attached atoms
    if len(attached_atoms)>2:
        AB = attached_positions[1] - attached_positions[0]
        AC = attached_positions[2] - attached_positions[0]

        # Calculate the normal vector (cross product of AB and AC)
        normal_vector = np.cross(AB, AC)
    
    elif len(attached_atoms)==2:
        AB = attached_positions[0] - radical_carbon_pos
        AC = attached_positions[1] - radical_carbon_pos
        normal_vector=-(AB+AC)


    # Normalize the normal vector to get a unit vector
    unit_vector = normal_vector / np.linalg.norm(normal_vector)

    # Calculate the outward vector
    outward_vector = radical_carbon_pos + unit_vector

    # Direction vector (normalized) from centroid1 to centroid2
    #direction = np.array([target_atom_position.x-hPosition.x ,target_atom_position.y- hPosition.y ,target_atom_position.z- hPosition.z])
    #direction = np.array([hPosition.x-target_atom_position.x ,hPosition.y-target_atom_position.y ,hPosition.z-target_atom_position.z])
    direction=outward_vector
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
    with open('molecules_at_distance.xyz', 'w') as f:
        f.write(f"{len(all_atoms)}\n\n")  # Number of atoms
        for atom_str in all_atoms:
            f.write(f"{atom_str}\n")

    print("XYZ file written successfully as 'molecules_at_distance.xyz'")

    return mol3

def place_molecules_vec_dih(mol1, index1 , mol2, index2, distance, neighbor):
    # Calculate centroids
    conf1 = mol1.GetConformer() 

    atm_Oc= getFirstNeighbour(mol=mol1,index=index1,target_atom='O')
    atm_Oo=getFirstNeighbour(mol=mol2,index=index2,target_atom='O')

    bond_pos1 = np.array(conf1.GetAtomPosition(index1))
    bond_pos2 = np.array(conf1.GetAtomPosition(atm_Oc))
    bond_vector = bond_pos2 - bond_pos1

    mol2 = transform_and_rotate(mol2, bond_vector, bond_pos1, index2, atm_Oo)

    conf2=mol2.GetConformer()


    # rdMolAlign.AlignMol(prbMol=mol2,refMol=mol1,atomMap=[(atm_Oc,0),(index1,index2)])

    target_atom_position=conf1.GetAtomPosition(index1)
    
    attack_atom_position=conf2.GetAtomPosition(index2)
    
    centroid2 = calculate_centroid(mol2)

    hIndex=getFirstNeighbour(mol1,index=index1,target_atom=neighbor)
    hPosition=conf1.GetAtomPosition(hIndex)
    OcPosition=conf1.GetAtomPosition(atm_Oc)
    

    # Direction vector (normalized) from centroid1 to centroid2
    #direction = np.array([target_atom_position.x-hPosition.x ,target_atom_position.y- hPosition.y ,target_atom_position.z- hPosition.z])
    direction1 = 3*np.array([hPosition.x-target_atom_position.x ,hPosition.y-target_atom_position.y ,hPosition.z-target_atom_position.z])
    direction2= np.array([OcPosition.x-target_atom_position.x ,OcPosition.y-target_atom_position.y ,OcPosition.z-target_atom_position.z])
    direction=direction1+direction2
    #direction=np.array(offset)
    norm_direction = direction / np.linalg.norm(direction)

    # Desired new centroid position for mol2
    new_centroid2 = np.array([target_atom_position.x + norm_direction[0]*distance ,
                              target_atom_position.y + norm_direction[1]*distance ,
                              target_atom_position.z + norm_direction[2]*distance ])

    # Translation vector
    translation_vector = new_centroid2 - np.array([attack_atom_position.x, attack_atom_position.y, attack_atom_position.z])

    # Translate mol2
    mol2 = translate_molecule(mol2, translation_vector)
    
    # offset=np.array([0.35702,-1.83115,-0.95044])
    # offset=offset/np.linalg.norm(offset)

    # direction=np.array([hPosition.x ,hPosition.y ,hPosition.z]) - offset

    # norm_direction = direction / np.linalg.norm(direction)

    # # Desired new centroid position for mol2
    # new_centroid2 = np.array([hPosition.x + norm_direction[0] * distance,
    #                           hPosition.y + norm_direction[1] * distance,
    #                           hPosition.z + norm_direction[2] * distance])

    # # Translation vector
    # translation_vector = new_centroid2 - np.array([attack_atom_position.x, attack_atom_position.y, attack_atom_position.z])

    # # Translate mol2
    # mol2 = translate_molecule(mol2, translation_vector)

    # mol3=place_molecules(mol1=mol1,index1=hIndex,mol2=mol2,index2=index2,distance=distance,offset=direction)
    mol3=Chem.CombineMols(mol1,mol2)

    tempConf= mol3.GetConformer()
    

    # rdMolTransforms.SetDihedralDeg(tempConf,atm_Oc,index1,mol1.GetNumAtoms()+1,atm_Oo,5.0)

    # Combine molecule coordinates
    all_atoms = []
    conformer = tempConf
    num_atoms = mol3.GetNumAtoms()
    for i in range(num_atoms):
        pos = conformer.GetAtomPosition(i)
        atom_symbol = mol3.GetAtomWithIdx(i).GetSymbol()
        all_atoms.append(f"{atom_symbol} {pos.x:.3f} {pos.y:.3f} {pos.z:.3f}")

    # Write to XYZ file
    with open('molecules_at_distance.xyz', 'w') as f:
        f.write(f"{len(all_atoms)}\n\n")  # Number of atoms
        for atom_str in all_atoms:
            f.write(f"{atom_str}\n")

    print("XYZ file written successfully as 'molecules_at_distance.xyz'")

    return mol3,hIndex

if __name__ == "__main__":
    # SMILES for n-pentane and chlorine radical
    react1_smiles = "CC([O])CCC"  # react1
    react2_smiles = "O=O"  # react2

    # Convert SMILES to RDKit molecule objects and add hydrogens
    react1_mol = Chem.AddHs(Chem.MolFromSmiles(react1_smiles))
    react2_mol = Chem.MolFromSmiles(react2_smiles)

    # Generate 3D coordinates for the molecules
    AllChem.EmbedMolecule(react1_mol, AllChem.ETKDG())
    AllChem.EmbedMolecule(react2_mol, AllChem.ETKDG())

    index1 = 1
    index2 = 1  # 7th atom
    desired_distance = 4 # Desired distance between centroids in Angstroms
    # offset=[0.83,1.12,-1.47]
    mol3=place_molecules_vec_dih(react1_mol, index1, react2_mol, index2, desired_distance,neighbor='H')
