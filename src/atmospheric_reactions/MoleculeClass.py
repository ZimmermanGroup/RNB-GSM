from rdkit import Chem

class Molecule():
    def __init__(self,molecule,Ea=None,deltaE=None,rds=None):
        self.smile=Chem.MolToSmiles(molecule,canonical=True)
        self.molecule=Chem.AddHs(Chem.MolFromSmiles(self.smile))
        self.parents=[] 
        if Ea!=None and Ea != 'N/A':
            self.Ea=round(Ea,2)
        else:
            self.Ea=Ea
        if deltaE!=None and deltaE != 'N/A':
            self.deltaE=round(deltaE,2)
        else:
            self.deltaE=deltaE
        self.rds=rds
        # self.primAncestor=None
        self.indicesOfAttack=self.find_attack_sites()

    def appendParent(self,molecule):
        if not molecule.parents:
            self.parents.append(molecule)
        else:
            for parent in molecule.parents: 
                self.parents.append(parent)
            self.parents.append(molecule)
    
    # def getDeltaE(self):
    #     parentEnergy=self.parents[-1].energy
    #     if parentEnergy!=None and self.energy!=None:
    #         deltaE=(self.energy-parentEnergy)*627.5
    #         return deltaE
    #     elif parentEnergy==None:
    #         print("Parent energy not updated")
    #     elif self.energy==None:
    #         print("Product energy not updated")
            
        
    # def appendAncestor(self,ances):
    #     if self.primAncestor==None:
    #         self.primAncestor=ances
    #     else:
    #         print('molecule already has an ancestor')
    
    def getParent(self):
        return self.parents[-1]
        
    def find_attack_sites(self):
        """
        This function takes a molecule as input and returns a list containing the first element
        of each group of equivalent carbons with hydrogen attached for both alkyl chains and molecules
        with carbonyl groups but if it has a radical site already in the molecule it returns the said site
        """
        # Parse the SMILES string into a molecule object
        mol = self.molecule
     
        
        if mol is None:
            raise ValueError("Invalid SMILES string")

        # Add explicit hydrogens
        #mol = Chem.AddHs(mol)

        radExist=False

        for atom in mol.GetAtoms():
            if atom.GetNumRadicalElectrons() > 0 and atom.GetAtomicNum!=1:
                idx=atom.GetIdx()
                radExist=True
        
        if radExist==True:
            indicesOfAttack=[]
            indicesOfAttack.append(idx)
            return indicesOfAttack
        else:
            # Compute atomic equivalence classes
            ranks = Chem.CanonicalRankAtoms(mol,breakTies=False)
            
            # Collect the first unique carbon index with hydrogen attached
            equiv_groups = {}
            for i, atom in enumerate(mol.GetAtoms()):
                if atom.GetAtomicNum() == 6:  # Check if the atom is a carbon
                    # Check if the carbon has any hydrogen attached
                    has_hydrogen = any(neighbor.GetAtomicNum() == 1 for neighbor in atom.GetNeighbors())
                    if has_hydrogen:
                        rank = ranks[i]
                        if rank not in equiv_groups:
                            equiv_groups[rank] = i

            # Return the list of the first element of each equivalent group
            indicesOfAttack = list(equiv_groups.values())
            return indicesOfAttack
        