from rdkit import Chem
from atmospheric_reactions.utils import load_stk_mol_list
from rdkit.Chem import Draw

def prepareReactant(file):

    string=load_stk_mol_list(file)
    mol=string[-1]
    mol=mol.to_rdkit_mol()
    mollist=list(Chem.GetMolFrags(mol=mol,asMols=True))

    return mollist
if __name__ == "__main__":
    file='codes/prepareReactant/string2.xyz'
    substruc=Chem.MolFromSmiles('ONO')
    reactant=prepareReactant(file)[0]

    img = Draw.MolToImage(reactant)
    img.show()
