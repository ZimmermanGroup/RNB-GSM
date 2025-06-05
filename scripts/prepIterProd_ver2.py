import os
from rdkit import Chem
import fnmatch
import pickle
from rdkit.Chem import Draw
from atmospheric_reactions.drawMolLineage import getLineage
from pathlib import Path
from rdkit.Chem import Descriptors

def generateMolImages(mol_list, save_path, molsPerRow=2, subImgSize=(200, 200), legends=None):
    """
    Generate a grid image of RDKit molecules and save it to a file.
    
    Parameters:
    - mol_list: List of RDKit molecule objects
    - save_path: Path to save the generated image file
    - molsPerRow: Number of molecules per row in the grid image
    - subImgSize: Tuple specifying the size of sub-images (each molecule)
    - legends: Optional list of legends for the molecules
    
    Returns:
    - None
    """
    # Generate the grid image
    img = Draw.MolsToGridImage([mol.molecule for mol in mol_list], molsPerRow=molsPerRow, subImgSize=subImgSize, legends=[f"Ea: {product.Ea} , deltaE: {product.deltaE}, RDS: {product.rds}" for product in mol_list])
    
    # Save the image to the specified path
    img.save(save_path)
    
def prepareIterProduct(path):
    """
    Separate a list of RDKit molecule objects into unique and duplicate lists
    based on their canonical SMILES.
    
    Parameters:
    - mol_list: List of RDKit molecule objects
    
    Returns:
    - unique_mols: List of unique RDKit molecule objects
    - duplicate_mols: List of duplicate RDKit molecule objects
    """
    # if not all(isinstance(mol, Chem.Mol) for mol in mol_list):
    #     raise ValueError("All elements in the list must be RDKit molecule objects.")

    products=[]
    parent=[]
    stableProducts=[]
    reactDir='/home/paraspb/Atmospheric/Atmospheric-Reactions/Reactants_Directory'
    reactantLogFile='Reactant_Log_2MethylPentane.txt'
    RLfiledir=os.path.join(reactDir,reactantLogFile)
    with open(RLfiledir,'a') as f:
        pass
    with open(RLfiledir,'rb') as f:
        lines=f.readlines()
    reactants=[line.strip().decode() for line in lines]
    print(reactants)

    for dirpath, _, filenames in os.walk(path):
        # if fnmatch.fnmatch:
        current_dir_name = os.path.basename(dirpath)
        for file in filenames:
            if file.endswith('.pickle') and fnmatch.fnmatch(file, "parent.pickle"):
                filepath=os.path.join(dirpath,file)
                # picklefile=open(filepath,'rb')
                with open(filepath, 'rb') as f:
                    obj = pickle.load(f)
                    parent.append(obj)
            elif file.endswith('.pickle') and fnmatch.fnmatch(file, "Reactants.pickle"):
                filepath=os.path.join(dirpath,file)
                # picklefile=open(filepath,'rb')
                with open(filepath, 'rb') as f:
                    obj = pickle.load(f)
                    parent.append(obj)
            elif file.endswith('.pickle') and fnmatch.fnmatch(current_dir_name, "Rxn_41"):
                filepath=os.path.join(dirpath,file)
                # picklefile=open(filepath,'rb')
                with open(filepath, 'rb') as f:
                    obj = pickle.load(f)
                    if hasattr(obj,'Ea'):
                        if Descriptors.ExactMolWt(obj.molecule)>55:
                            products.append(obj)
                        smile=Chem.MolToSmiles(obj.parents[-1].molecule, canonical=True)
                        if any(smile in x for x in reactants):
                            pass
                        else:
                            with open(RLfiledir,'a') as f:
                                f.write(smile+'\n')
                            reactants.append(smile)
                    
            elif file.endswith('.pickle') and fnmatch.fnmatch(current_dir_name, "Rxn_42"):
                filepath=os.path.join(dirpath,file)
                # picklefile=open(filepath,'rb')
                with open(filepath, 'rb') as f:
                    obj = pickle.load(f)
                    if hasattr(obj,'Ea'):
                        if Descriptors.ExactMolWt(obj.molecule)>55:
                            products.append(obj)
                        smile=Chem.MolToSmiles(obj.parents[-1].molecule, canonical=True)
                        if any(smile in x for x in reactants):
                            pass
                        else:
                            with open(RLfiledir,'a') as f:
                                f.write(smile+'\n')
                            reactants.append(smile)
                    
            elif file.endswith('.pickle') and fnmatch.fnmatch(current_dir_name, "Rxn_43"):
                filepath=os.path.join(dirpath,file)
                # picklefile=open(filepath,'rb')
                
                with open(filepath, 'rb') as f:
                    obj = pickle.load(f)
                    if hasattr(obj,'Ea'):
                        products.append(obj)
                        smile=Chem.MolToSmiles(obj.parents[-1].molecule, canonical=True)
                        if any(smile in x for x in reactants):
                            pass
                        else:
                            with open(RLfiledir,'a') as f:
                                f.write(smile+'\n')
                            reactants.append(smile)

    unique_mols = []
    duplicate_mols = []
    parent_mols = []
    seen_canonical_smiles = {}  # Dictionary to store SMILES as keys and molecule objects as values
    parent_canonical_smiles = set()

    for mol in parent:
        # Generate canonical SMILES
        canonical_smiles = Chem.MolToSmiles(mol.molecule, canonical=True)
        parent_canonical_smiles.add(canonical_smiles)
    
    for mol in products:
        # Generate canonical SMILES
        canonical_smiles = Chem.MolToSmiles(mol.molecule, canonical=True)
        
        if canonical_smiles in seen_canonical_smiles:
            # Compare activation barriers
            existing_mol = seen_canonical_smiles[canonical_smiles]
            if hasattr(mol, 'Ea') and hasattr(existing_mol, 'Ea'):
                if mol.Ea < existing_mol.Ea:
                    # Replace with lower barrier molecule
                    duplicate_mols.append(existing_mol)
                    unique_mols.remove(existing_mol)
                    unique_mols.append(mol)
                    seen_canonical_smiles[canonical_smiles] = mol
                else:
                    duplicate_mols.append(mol)
            else:
                duplicate_mols.append(mol)
        # elif canonical_smiles in parent_canonical_smiles:
        #     parent_mols.append(mol)
        else: 
            unique_mols.append(mol)
            seen_canonical_smiles[canonical_smiles] = mol

            radExist = False
            for atom in mol.molecule.GetAtoms():
                if atom.GetNumRadicalElectrons() > 0:
                    radExist = True
                    
            if radExist == False:
                stableProducts.append(mol)
    
    folPath=os.path.join(path,'Products')
    prodDir=Path(folPath)
    prodDir.mkdir(parents=True,exist_ok=True)
    os.chdir(prodDir)
    
    productfile='UniqueProducts.pickle'
    filepath=os.path.join(prodDir,productfile)
    with open(filepath, 'wb') as f:
        for product in unique_mols:
            pickle.dump(product, f)
    
    
    allProductFile='AllProducts.pickle'
    filepath=os.path.join(prodDir,allProductFile)
    with open(filepath, 'wb') as f:
        for product in products:
            pickle.dump(product, f)
    
    stabProdFile='Stable_products.pickle'
    filepath=os.path.join(prodDir,stabProdFile)
    with open(filepath, 'wb') as f:
        for product in stableProducts:
            pickle.dump(product, f)
    
    # folPath=os.path.join(path,'Lineage_Figs')
    # newDir=Path(folPath)
    # newDir.mkdir(parents=True,exist_ok=True)
    # os.chdir(newDir)
    # for product in stableProducts:
    #     lineage=product.parents
    #     lineage.append(product)
    #     getLineage(lineage)
    # os.chdir('../')

    dupeProdfile='dupe_products.pickle'
    filepath=os.path.join(prodDir,dupeProdfile)
    with open(filepath, 'wb') as f:
        for product in duplicate_mols:
            pickle.dump(product, f)
    
    productfile='parent_mols.pickle'
    filepath=os.path.join(prodDir,productfile)
    with open(filepath, 'wb') as f:
        for product in parent_mols:
            pickle.dump(product, f)
    
    generateMolImages([product for product in products], os.path.join(prodDir,"Allprod_grid.png"), molsPerRow=4, subImgSize=(300, 300))
    # generateMolImages([dupe.molecule for dupe in duplicate_mols], os.path.join(prodDir,"dupe_grid.png"), molsPerRow=4, subImgSize=(150, 150))
    generateMolImages([stab for stab in stableProducts], os.path.join(prodDir,"StabProd_grid.png"), molsPerRow=4, subImgSize=(300, 300))
    generateMolImages([uniq for uniq in unique_mols], os.path.join(prodDir,"UniProd_grid.png"), molsPerRow=4, subImgSize=(300, 300))
    
    os.chdir('../')
    
    return products, unique_mols, stableProducts, duplicate_mols

base_path=''

products, products_reactants,stabProds,duplicateMols=prepareIterProduct(base_path)

# prodMol=[]
# stabMols=[]
# dupeMol=[]
# uniqueMols=[]

# for prod in products:
#     prodMol.append(prod.molecule)
# for uniq in products_reactants:
#     uniqueMols.append(uniq.molecule)
# for stab in stabProds:
#     stabMols.append(stab.molecule)
# for dupe in duplicateMols:
#     duplicateMols.append(dupe.molecule)

# generateMolImages(prodMol, os.path.join(base_path,"Allprod_grid.png"), molsPerRow=4, subImgSize=(150, 150))
# generateMolImages(dupeMol, os.path.join(base_path,"dupe_grid.png"), molsPerRow=4, subImgSize=(150, 150))
# generateMolImages(stabMols, os.path.join(base_path,"StabProd_grid.png"), molsPerRow=4, subImgSize=(150, 150))
# generateMolImages(uniqueMols, os.path.join(base_path,"UniProd_grid.png"), molsPerRow=4, subImgSize=(150, 150))