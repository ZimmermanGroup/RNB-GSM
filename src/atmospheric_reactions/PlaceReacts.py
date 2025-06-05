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

def place_molecules_rad(mol1, index1, mol2, index2, distance, min_atom_distance=1.7, max_rotation_attempts=10):
    """
    Places mol2 near the radical site of mol1 while ensuring index2 is the closest atom to index1.
    If another atom of mol2 is closer to index1 than index2, the function rotates mol2.
    
    Parameters:
    - mol1, mol2: RDKit molecules
    - index1, index2: Atom indices for alignment (index2 should be closest to index1)
    - distance: Initial desired distance 
    - min_atom_distance: Minimum allowed distance between any atoms (Angstroms)
    - max_rotation_attempts: Maximum number of rotational attempts (not used in this implementation)
    
    Returns:
    - Combined molecule
    """
    conf1 = mol1.GetConformer() 
    conf2 = mol2.GetConformer()

    target_atom_position = conf1.GetAtomPosition(index1)
    radical_carbon = mol1.GetAtomWithIdx(index1)
    
    attack_atom_position = conf2.GetAtomPosition(index2)
    
    # Get attached atoms and calculate placement vector
    attached_atoms = [neighbor for neighbor in radical_carbon.GetNeighbors()]
    print(f"Radical atom has {len(attached_atoms)} attachments")
    attached_positions = [conf1.GetAtomPosition(atom.GetIdx()) for atom in attached_atoms]
    radical_carbon_pos = np.array([target_atom_position.x, target_atom_position.y, target_atom_position.z])
    attached_positions = np.array([[pos.x, pos.y, pos.z] for pos in attached_positions])
    
    # Calculate normal vector based on geometry
    if len(attached_atoms) > 2:
        AB = attached_positions[1] - attached_positions[0]
        AC = attached_positions[2] - attached_positions[0]
        normal_vector = np.cross(AB, AC)
    elif len(attached_atoms) == 2:
        AB = attached_positions[0] - radical_carbon_pos
        AC = attached_positions[1] - radical_carbon_pos
        normal_vector = -(AB + AC)
    else:
        # For a radical with only one attachment, use that direction
        AB = attached_positions[0] - radical_carbon_pos
        normal_vector = -AB

    # Normalize vectors
    unit_vector = normal_vector / np.linalg.norm(normal_vector)
    
    # Calculate new position for mol2 at the specified distance
    new_centroid2 = radical_carbon_pos + unit_vector * distance
    
    # Translation vector to move mol2 into position
    translation_vector = new_centroid2 - np.array([attack_atom_position.x, 
                                                 attack_atom_position.y, 
                                                 attack_atom_position.z])
    
    # Translate mol2
    mol2 = translate_molecule(mol2, translation_vector)
    
    # Now check if any atom in mol2 (other than index2) is closer to the attack site than index2
    conf2 = mol2.GetConformer()
    target_pos = np.array([target_atom_position.x, target_atom_position.y, target_atom_position.z])
    index2_pos = np.array([conf2.GetAtomPosition(index2).x, 
                          conf2.GetAtomPosition(index2).y, 
                          conf2.GetAtomPosition(index2).z])
    index2_distance = np.linalg.norm(target_pos - index2_pos)
    
    wrong_orientation = False
    
    # Check if any other atom in mol2 is closer to the target than index2
    for i in range(mol2.GetNumAtoms()):
        if i == index2:
            continue
        
        atom_pos = np.array([conf2.GetAtomPosition(i).x, 
                            conf2.GetAtomPosition(i).y, 
                            conf2.GetAtomPosition(i).z])
        atom_distance = np.linalg.norm(target_pos - atom_pos)
        
        if atom_distance < index2_distance:
            print(f"Atom {i} is closer to the target than atom {index2}. Rotating molecule.")
            wrong_orientation = True
            break
    
    # If wrong orientation, rotate 180 degrees around an axis perpendicular to the connection line
    if wrong_orientation:
        # Create a vector perpendicular to the connection line
        connection_vector = index2_pos - target_pos
        
        # Find a perpendicular vector (any will do)
        if abs(connection_vector[0]) < abs(connection_vector[1]):
            perpendicular = np.array([1, 0, 0])
        else:
            perpendicular = np.array([0, 1, 0])
            
        rotation_axis = np.cross(connection_vector, perpendicular)
        rotation_axis = rotation_axis / np.linalg.norm(rotation_axis)
        
        # Create rotation matrix for 180 degrees around this axis
        angle = np.pi  # 180 degrees
        cos_angle = np.cos(angle)
        sin_angle = np.sin(angle)
        
        # Rodrigues rotation formula
        rotation_matrix = np.zeros((3, 3))
        
        # Diagonal elements
        rotation_matrix[0][0] = cos_angle + rotation_axis[0]**2 * (1 - cos_angle)
        rotation_matrix[1][1] = cos_angle + rotation_axis[1]**2 * (1 - cos_angle)
        rotation_matrix[2][2] = cos_angle + rotation_axis[2]**2 * (1 - cos_angle)
        
        # Off-diagonal elements
        rotation_matrix[0][1] = rotation_axis[0] * rotation_axis[1] * (1 - cos_angle) - rotation_axis[2] * sin_angle
        rotation_matrix[0][2] = rotation_axis[0] * rotation_axis[2] * (1 - cos_angle) + rotation_axis[1] * sin_angle
        rotation_matrix[1][0] = rotation_axis[1] * rotation_axis[0] * (1 - cos_angle) + rotation_axis[2] * sin_angle
        rotation_matrix[1][2] = rotation_axis[1] * rotation_axis[2] * (1 - cos_angle) - rotation_axis[0] * sin_angle
        rotation_matrix[2][0] = rotation_axis[2] * rotation_axis[0] * (1 - cos_angle) - rotation_axis[1] * sin_angle
        rotation_matrix[2][1] = rotation_axis[2] * rotation_axis[1] * (1 - cos_angle) + rotation_axis[0] * sin_angle
        
        # Apply rotation around the connection line
        for i in range(mol2.GetNumAtoms()):
            if i == index2:  # Keep index2 fixed
                continue
                
            atom_pos = np.array([conf2.GetAtomPosition(i).x, 
                                conf2.GetAtomPosition(i).y, 
                                conf2.GetAtomPosition(i).z])
            
            # Vector from index2 to current atom
            relative_pos = atom_pos - index2_pos
            
            # Rotate this vector
            rotated_pos = np.dot(rotation_matrix, relative_pos) + index2_pos
            
            # Set new position
            conf2.SetAtomPosition(i, Point3D(rotated_pos[0], rotated_pos[1], rotated_pos[2]))
    
    # Check for any atom overlaps and adjust if needed
    any_overlap = True
    adjust_iterations = 0
    max_adjust_iterations = 5
    
    while any_overlap and adjust_iterations < max_adjust_iterations:
        any_overlap = False
        conf1 = mol1.GetConformer()
        conf2 = mol2.GetConformer()
        
        for i in range(mol1.GetNumAtoms()):
            pos1 = np.array([conf1.GetAtomPosition(i).x, 
                           conf1.GetAtomPosition(i).y, 
                           conf1.GetAtomPosition(i).z])
            
            for j in range(mol2.GetNumAtoms()):
                pos2 = np.array([conf2.GetAtomPosition(j).x, 
                               conf2.GetAtomPosition(j).y, 
                               conf2.GetAtomPosition(j).z])
                
                atom_distance = np.linalg.norm(pos1 - pos2)
                
                # Ignore the intended connection point
                if i == index1 and j == index2:
                    continue
                
                if atom_distance < min_atom_distance:
                    any_overlap = True
                    print(f"Overlap detected: Atoms {i} and {j} are {atom_distance:.2f}Å apart")
                    break
            
            if any_overlap:
                break
        
        if any_overlap:
            # Move molecule slightly further away
            adjust_distance = distance + (adjust_iterations + 1) * 0.2
            print(f"Adjusting distance to {adjust_distance}Å")
            
            # Recalculate position at new distance
            new_centroid2 = radical_carbon_pos + unit_vector * adjust_distance
            
            # Update translation vector
            new_index2_pos = np.array([conf2.GetAtomPosition(index2).x, 
                                     conf2.GetAtomPosition(index2).y, 
                                     conf2.GetAtomPosition(index2).z])
            translation_vector = new_centroid2 - new_index2_pos
            
            # Translate mol2
            mol2 = translate_molecule(mol2, translation_vector)
        
        adjust_iterations += 1
    
    # Combine molecules
    mol3 = Chem.CombineMols(mol1, mol2)

    # Write XYZ file
    all_atoms = []
    for mol in [mol1, mol2]:
        conformer = mol.GetConformer()
        num_atoms = mol.GetNumAtoms()
        for i in range(num_atoms):
            pos = conformer.GetAtomPosition(i)
            atom_symbol = mol.GetAtomWithIdx(i).GetSymbol()
            all_atoms.append(f"{atom_symbol} {pos.x:.3f} {pos.y:.3f} {pos.z:.3f}")

    with open('molecules_at_distance.xyz', 'w') as f:
        f.write(f"{len(all_atoms)}\n\n")  # Number of atoms
        for atom_str in all_atoms:
            f.write(f"{atom_str}\n")

    print("XYZ file written successfully as 'molecules_at_distance.xyz'")

    return mol3

def place_molecules_rad(mol1, index1, mol2, index2, distance, min_atom_distance=1.7, max_rotation_attempts=10):
    """
    Specialized function for placing O2 (oxygen molecule) near the radical site of mol1.
    
    Parameters:
    - mol1: RDKit molecule with the radical site
    - index1: Index of the radical atom in mol1
    - mol2: Oxygen molecule (O=O)
    - index2: Index of the oxygen atom in mol2 that should be closest to the radical site
    - distance: Initial desired distance between attack points
    - min_atom_distance: Minimum allowed distance between any atoms (Angstroms)
    - max_rotation_attempts: Maximum number of rotational attempts if needed
    
    Returns:
    - Combined molecule
    """
    conf1 = mol1.GetConformer() 
    conf2 = mol2.GetConformer()

    # Check if mol2 is actually O2
    if mol2.GetNumAtoms() != 2 or not all(mol2.GetAtomWithIdx(i).GetSymbol() == 'O' for i in range(2)):
        print("Warning: This function is optimized for O2 molecules. Using standard placement instead.")
        return place_molecules_rad(mol1, index1, mol2, index2, distance, min_atom_distance, max_rotation_attempts)
    
    target_atom_position = conf1.GetAtomPosition(index1)
    radical_carbon = mol1.GetAtomWithIdx(index1)
    
    attack_atom_position = conf2.GetAtomPosition(index2)
    other_o_index = 0 if index2 == 1 else 1
    
    # Get attached atoms and calculate placement vector
    attached_atoms = [neighbor for neighbor in radical_carbon.GetNeighbors()]
    print(f"Radical atom has {len(attached_atoms)} attachments")
    attached_positions = [conf1.GetAtomPosition(atom.GetIdx()) for atom in attached_atoms]
    radical_carbon_pos = np.array([target_atom_position.x, target_atom_position.y, target_atom_position.z])
    attached_positions = np.array([[pos.x, pos.y, pos.z] for pos in attached_positions])
    
    # Calculate normal vector based on geometry - optimized for radical site
    if len(attached_atoms) > 2:
        AB = attached_positions[1] - attached_positions[0]
        AC = attached_positions[2] - attached_positions[0]
        normal_vector = np.cross(AB, AC)
    elif len(attached_atoms) == 2:
        AB = attached_positions[0] - radical_carbon_pos
        AC = attached_positions[1] - radical_carbon_pos
        normal_vector = -(AB + AC)  # Direction away from the attachments
    else:
        # For a radical with only one attachment, use that direction
        AB = attached_positions[0] - radical_carbon_pos
        normal_vector = -AB  # Direction away from the attachment

    # Normalize vectors
    unit_vector = normal_vector / np.linalg.norm(normal_vector)
    
    # Calculate new position for the attacking O atom at the specified distance
    new_o_pos = radical_carbon_pos + unit_vector * distance
    
    # Get the O=O bond vector in the O2 molecule
    other_o_pos = conf2.GetAtomPosition(other_o_index)
    o2_bond_vector = np.array([attack_atom_position.x - other_o_pos.x,
                              attack_atom_position.y - other_o_pos.y,
                              attack_atom_position.z - other_o_pos.z])
    
    # Align O2 with approach direction (parallel to radical site)
    # This puts O2 perpendicular to the approach vector for better reactivity
    
    # Translation vector to move mol2 into position
    translation_vector = new_o_pos - np.array([attack_atom_position.x, 
                                             attack_atom_position.y, 
                                             attack_atom_position.z])
    
    # Translate O2 molecule
    mol2 = translate_molecule(mol2, translation_vector)
    
    # Ensure proper orientation by checking distances
    conf2 = mol2.GetConformer()
    target_pos = np.array([target_atom_position.x, target_atom_position.y, target_atom_position.z])
    index2_pos = np.array([conf2.GetAtomPosition(index2).x, 
                          conf2.GetAtomPosition(index2).y, 
                          conf2.GetAtomPosition(index2).z])
    other_o_pos = np.array([conf2.GetAtomPosition(other_o_index).x,
                           conf2.GetAtomPosition(other_o_index).y,
                           conf2.GetAtomPosition(other_o_index).z])
    
    # If the other oxygen atom is closer to the radical than the intended oxygen,
    # rotate the molecule 180 degrees around an appropriate axis
    if np.linalg.norm(target_pos - other_o_pos) < np.linalg.norm(target_pos - index2_pos):
        print(f"Wrong O2 orientation detected. Rotating molecule.")
        
        # Create a rotation axis perpendicular to both the O=O bond and the approach vector
        bond_vector = other_o_pos - index2_pos
        rotation_axis = np.cross(bond_vector, unit_vector)
        if np.linalg.norm(rotation_axis) < 1e-10:  # If vectors are parallel
            # Choose any perpendicular vector
            if abs(unit_vector[0]) < abs(unit_vector[1]):
                perpendicular = np.array([1, 0, 0])
            else:
                perpendicular = np.array([0, 1, 0])
            rotation_axis = np.cross(unit_vector, perpendicular)
            
        rotation_axis = rotation_axis / np.linalg.norm(rotation_axis)
        
        # Create rotation matrix for 180 degrees
        angle = np.pi  # 180 degrees
        cos_angle = np.cos(angle)
        sin_angle = np.sin(angle)
        
        # Rodrigues rotation formula
        rotation_matrix = np.zeros((3, 3))
        rotation_matrix[0][0] = cos_angle + rotation_axis[0]**2 * (1 - cos_angle)
        rotation_matrix[1][1] = cos_angle + rotation_axis[1]**2 * (1 - cos_angle)
        rotation_matrix[2][2] = cos_angle + rotation_axis[2]**2 * (1 - cos_angle)
        rotation_matrix[0][1] = rotation_axis[0] * rotation_axis[1] * (1 - cos_angle) - rotation_axis[2] * sin_angle
        rotation_matrix[0][2] = rotation_axis[0] * rotation_axis[2] * (1 - cos_angle) + rotation_axis[1] * sin_angle
        rotation_matrix[1][0] = rotation_axis[1] * rotation_axis[0] * (1 - cos_angle) + rotation_axis[2] * sin_angle
        rotation_matrix[1][2] = rotation_axis[1] * rotation_axis[2] * (1 - cos_angle) - rotation_axis[0] * sin_angle
        rotation_matrix[2][0] = rotation_axis[2] * rotation_axis[0] * (1 - cos_angle) - rotation_axis[1] * sin_angle
        rotation_matrix[2][1] = rotation_axis[2] * rotation_axis[1] * (1 - cos_angle) + rotation_axis[0] * sin_angle
        
        # Apply rotation
        for i in range(mol2.GetNumAtoms()):
            atom_pos = np.array([conf2.GetAtomPosition(i).x, 
                                conf2.GetAtomPosition(i).y, 
                                conf2.GetAtomPosition(i).z])
            rotated_pos = np.dot(rotation_matrix, atom_pos - index2_pos) + index2_pos
            conf2.SetAtomPosition(i, Point3D(rotated_pos[0], rotated_pos[1], rotated_pos[2]))
    
    # Check for any atom overlaps and adjust if needed
    any_overlap = True
    adjust_iterations = 0
    max_adjust_iterations = 5
    
    while any_overlap and adjust_iterations < max_adjust_iterations:
        any_overlap = False
        conf1 = mol1.GetConformer()
        conf2 = mol2.GetConformer()
        
        for i in range(mol1.GetNumAtoms()):
            pos1 = np.array([conf1.GetAtomPosition(i).x, 
                           conf1.GetAtomPosition(i).y, 
                           conf1.GetAtomPosition(i).z])
            
            for j in range(mol2.GetNumAtoms()):
                pos2 = np.array([conf2.GetAtomPosition(j).x, 
                               conf2.GetAtomPosition(j).y, 
                               conf2.GetAtomPosition(j).z])
                
                atom_distance = np.linalg.norm(pos1 - pos2)
                
                # Ignore the intended connection point
                if i == index1 and j == index2:
                    continue
                
                if atom_distance < min_atom_distance:
                    any_overlap = True
                    print(f"Overlap detected: Atoms {i} and {j} are {atom_distance:.2f}Å apart")
                    break
            
            if any_overlap:
                break
        
        if any_overlap:
            # Move molecule slightly further away
            adjust_distance = distance + (adjust_iterations + 1) * 0.2
            print(f"Adjusting distance to {adjust_distance}Å")
            
            # Recalculate position at new distance
            new_o_pos = radical_carbon_pos + unit_vector * adjust_distance
            
            # Update translation vector
            index2_pos = np.array([conf2.GetAtomPosition(index2).x, 
                                 conf2.GetAtomPosition(index2).y, 
                                 conf2.GetAtomPosition(index2).z])
            translation_vector = new_o_pos - index2_pos
            
            # Translate mol2
            mol2 = translate_molecule(mol2, translation_vector)
        
        adjust_iterations += 1
    
    # Combine molecules
    mol3 = Chem.CombineMols(mol1, mol2)

    # Write XYZ file
    all_atoms = []
    for mol in [mol1, mol2]:
        conformer = mol.GetConformer()
        num_atoms = mol.GetNumAtoms()
        for i in range(num_atoms):
            pos = conformer.GetAtomPosition(i)
            atom_symbol = mol.GetAtomWithIdx(i).GetSymbol()
            all_atoms.append(f"{atom_symbol} {pos.x:.3f} {pos.y:.3f} {pos.z:.3f}")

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
    react1_smiles = "C(C)[C]CC"  # react1
    react2_smiles = "O=O"  # react2

    # Convert SMILES to RDKit molecule objects and add hydrogens
    react1_mol = Chem.AddHs(Chem.MolFromSmiles(react1_smiles))
    react2_mol = Chem.MolFromSmiles(react2_smiles)

    # Generate 3D coordinates for the molecules
    AllChem.EmbedMolecule(react1_mol, AllChem.ETKDG())
    AllChem.EmbedMolecule(react2_mol, AllChem.ETKDG())

    index1 = 2
    index2 = 1  # 7th atom
    desired_distance = 3 # Desired distance between centroids in Angstroms
    # offset=[0.83,1.12,-1.47]
    mol3=place_molecules_rad(react1_mol, index1, react2_mol, index2,distance=3 )
