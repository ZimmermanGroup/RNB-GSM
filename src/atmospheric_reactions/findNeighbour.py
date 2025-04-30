from rdkit import Chem

def getFirstNeighbour(mol, index, target_atom):
    """
    Finds the index of the first instance of the specified atom (H, C, O, N)
    that is attached to the given carbon index in a molecule.

    Parameters:
    - smiles (str): The SMILES string of the molecule.
    - carbon_index (int): The index of the target carbon atom.
    - target_atom (str): The target atom ('H' for hydrogen, 'C' for carbon, 'O' for oxygen, 'N' for nitrogen).

    Returns:
    - int: The index of the first specified atom attached to the carbon, or -1 if not found.
    """
    atom_symbols = {'H': 1, 'C': 6, 'O': 8, 'N': 7}
    
    if target_atom not in atom_symbols:
        raise ValueError("target_atom must be one of 'H', 'C', 'O', or 'N'")
    
    
    target_atomic_num = atom_symbols[target_atom]
    
    # Loop through neighbors of the specified carbon atom
    for neighbor in mol.GetAtomWithIdx(index).GetNeighbors():
        if neighbor.GetAtomicNum() == target_atomic_num:
            return neighbor.GetIdx()
    
    # Return -1 if no target atom found
    return -1


def getAllNeighbour(mol, index, target_atom):
    """
    Finds the indices of all instances of the specified atom (H, C, O, N)
    that are attached to the given carbon index in a molecule.

    Parameters:
    - smiles (str): The SMILES string of the molecule.
    - carbon_index (int): The index of the target carbon atom.
    - target_atom (str): The target atom ('H' for hydrogen, 'C' for carbon, 'O' for oxygen, 'N' for nitrogen).

    Returns:
    - list: A list of indices of the specified atoms attached to the carbon, or an empty list if none are found.
    """
    atom_symbols = {'H': 1, 'C': 6, 'O': 8, 'N': 7}
    
    if target_atom not in atom_symbols:
        raise ValueError("target_atom must be one of 'H', 'C', 'O', or 'N'")
    
    
    target_atomic_num = atom_symbols[target_atom]
    
    # List to store the indices of the target atoms
    target_indices = []
    
    # Loop through neighbors of the specified carbon atom
    for neighbor in mol.GetAtomWithIdx(index).GetNeighbors():
        if neighbor.GetAtomicNum() == target_atomic_num:
            target_indices.append(neighbor.GetIdx())
    
    return target_indices


if __name__ == "__main__":
    # Example usage:
    smiles = "CCC"  # Example SMILES string
    carbon_index = 1  # Replace with the carbon index you have
    target_atom = 'C'  # The atom type you're searching for ('H', 'C', 'O', 'N')

    mol = Chem.MolFromSmiles(smiles)
        
    # Ensure the molecule has hydrogen atoms explicitly
    mol = Chem.AddHs(mol)

    index = getAllNeighbour(mol, carbon_index, target_atom)
    print(f"Index of the first {target_atom} attached to carbon at index {carbon_index}: {index}")