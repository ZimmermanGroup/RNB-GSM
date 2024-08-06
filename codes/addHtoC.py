from rdkit import Chem
from rdkit.Chem import Draw

def hydrogenate_carbons(smiles):
    """
    Convert a SMILES string to a molecule and explicitly add hydrogen atoms to carbon atoms.
    
    Parameters:
    smiles (str): A SMILES string representing the molecule.
    
    Returns:
    Chem.Mol: A molecule with explicit hydrogen atoms added to the carbon atoms.
    """
    # Convert the SMILES string to a molecule object
    molecule_1 = Chem.MolFromSmiles(smiles)
    molecule=Chem.rdmolops.RemoveAllHs(molecule_1)
    
    # Create an editable version of the molecule
    editable_molecule = Chem.EditableMol(molecule)

    atom_idx=molecule.GetNumAtoms()
    
    # Iterate over the atoms in the molecule
    for atom in molecule.GetAtoms():
        if atom.GetAtomicNum() == 6:  # Carbon atoms
            num_hydrogens = 4 - atom.GetDegree()  # Calculate missing hydrogens for valence completion
            if num_hydrogens > 0:
                for i in range(num_hydrogens):
                    editable_molecule.AddAtom(Chem.Atom(1))  # Add hydrogen atom
                    editable_molecule.AddBond(atom.GetIdx(), atom_idx, Chem.BondType.SINGLE)
                    atom_idx+=1
    
    # Convert back to a molecule object
    molecule_with_hs = editable_molecule.GetMol()
    return molecule_with_hs

# Example usage
smiles = 'CCCCCO[O]'# Ethanol
hydrogenated_molecule = hydrogenate_carbons(smiles)
print('{smiles}')

# Draw the molecule
img = Draw.MolToImage(hydrogenated_molecule, size=(300, 300))
img.show()