from rdkit import Chem
from atmospheric_reactions.findNeighbour import getFirstNeighbour
from rdkit.Chem import Draw

def removeOneH(molecule,index):

    editable_mol = Chem.RWMol(molecule)
    hIndex=getFirstNeighbour(mol=molecule,index=index,target_atom='H')

    editable_mol.RemoveBond(index, hIndex)
    editable_mol.RemoveAtom(hIndex)

    return editable_mol

if __name__ == "__main__":
    alkane= Chem.AddHs(Chem.MolFromSmiles("CCCCC"))
    mol=removeOneH(alkane,2)

    img = Draw.MolToImage(mol)
    img.show()
