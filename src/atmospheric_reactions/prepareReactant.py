from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit.Chem import Draw
from atmospheric_reactions.removeOneH import removeOneH
from atmospheric_reactions.findNeighbour import getFirstNeighbour


def removeOneH(molecule,index):

    editable_mol = Chem.RWMol(molecule)
    hIndex=getFirstNeighbour(mol=molecule,index=index,target_atom='H')

    editable_mol.RemoveBond(index, hIndex)
    editable_mol.RemoveAtom(hIndex)

    return editable_mol
def prepareProducts(initialMol, fragmentMol, atom_index):
    """
    Add a fragment to a molecule at a specific atom index.
    
    Parameters:
    initial_smiles (str): SMILES representation of the initial molecule.
    fragment_smiles (str): SMILES representation of the fragment to be added.
    atom_index (int): Index of the atom in the initial molecule where the fragment will be attached.
    
    Returns:
    RDKit.Chem.Mol: The new molecule with the fragment attached.
    """
    
    # Convert SMILES to molecule objects

    if initialMol is None:
        raise ValueError("Invalid initial SMILES string.")
    if fragmentMol is None:
        raise ValueError("Invalid fragment SMILES string.")

    
    valency_dict = {
        'H': 1,
        'C': 4,
        'N': 3,
        'O': 2,
        'F': 1,
        'Cl': 1,
        'Br': 1,
        'I': 1,
        'P': 5,
        'S': 2
    }
    
    atom=initialMol.GetAtomWithIdx(atom_index)
    atomSym=atom.GetSymbol()
    expectedValence=valency_dict[atomSym]

    if atom.GetExplicitValence()==expectedValence:
        initialMol=removeOneH(molecule=initialMol,index=atom_index)
    
   
    # Create an editable molecule
    editable_mol = Chem.EditableMol(initialMol)
    
    # Attach the fragment to the specified index
    # Get atom indices of the fragment
    fragment_atom_indices = [editable_mol.AddAtom(atom) for atom in fragmentMol.GetAtoms()]
    
    # Add bonds within the fragment
    for bond in fragmentMol.GetBonds():
        a1 = fragment_atom_indices[bond.GetBeginAtomIdx()]
        a2 = fragment_atom_indices[bond.GetEndAtomIdx()]
        editable_mol.AddBond(a1, a2, bond.GetBondType())
    
    # Add bond between the initial molecule and the fragment
    editable_mol.AddBond(atom_index, fragment_atom_indices[0], Chem.BondType.SINGLE)
    
    # Create the new molecule
    new_mol = editable_mol.GetMol()
    
    # Optionally sanitize and generate 2D coordinates
    Chem.SanitizeMol(new_mol)
    # AllChem.Compute2DCoords(new_mol)
    
    # Return the new molecule
    return new_mol

if __name__ == "__main__":
# Example usage
    initial_smiles = 'CCCCC'  # Ethanol
    fragment_smiles = 'O[O]'  # Oxygen molecule with one radical
    atom_index = 1  # Attach to second carbon
    initial_mol = Chem.AddHs(Chem.MolFromSmiles(initial_smiles))
    fragment_mol = Chem.MolFromSmiles(fragment_smiles)

    new_molecule = prepareProducts(initial_mol, fragment_mol, atom_index)
    new_smiles = Chem.MolToSmiles(new_molecule)
    print(f'New Molecule: {new_smiles}')
    img = Draw.MolToImage(new_molecule)
    img.show()