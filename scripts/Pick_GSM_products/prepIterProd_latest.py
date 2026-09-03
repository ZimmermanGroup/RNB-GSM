import os
from rdkit import Chem
import fnmatch
import pickle
from rdkit.Chem import Draw
from atmospheric_reactions.drawMolLineage import getLineage
from atmospheric_reactions.run_config import load_config, iteration_dir, reactant_log_path, next_iteration_number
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
    # Generate legends with SMILES, Ea, deltaE, and RDS information
    if legends is None:
        legends = []
        for product in mol_list:
            smiles = Chem.MolToSmiles(product, canonical=True)
            # Break long SMILES into multiple lines instead of truncating
            if len(smiles) > 25:
                # Split SMILES into chunks of 25 characters
                smiles_lines = []
                for i in range(0, len(smiles), 25):
                    smiles_lines.append(smiles[i:i+25])
                smiles_display = '\n'.join(smiles_lines)
            else:
                smiles_display = smiles
            
            legend = f"SMILES:\n{smiles_display}\nEa: {getattr(product, 'Ea', 'N/A')}\nΔE: {getattr(product, 'deltaE', 'N/A')}\nRDS: {getattr(product, 'rds', 'N/A')}"
            legends.append(legend)
    
    # Generate the grid image with larger font size
    img = Draw.MolsToGridImage(
        mol_list, 
        molsPerRow=molsPerRow, 
        subImgSize=subImgSize, 
        legends=legends,
        legendFontSize=120  # Increased from 80 to 120 for bigger labels
    )
    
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
    product_info = []  # Store product info including source path
    RLfiledir=reactant_log_path(cfg)
    RLfiledir.parent.mkdir(parents=True, exist_ok=True)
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
                relative_path = os.path.relpath(filepath, path)
                # picklefile=open(filepath,'rb')
                with open(filepath, 'rb') as f:
                    obj = pickle.load(f)
                    if hasattr(obj,'Ea'):
                        if Descriptors.ExactMolWt(obj.molecule)>44:
                            products.append(obj)
                            # Store product info with source path
                            product_info.append({
                                'molecule': obj,
                                'relative_path': relative_path,
                                'reaction_type': 'Rxn_41'
                            })
                        smile=Chem.MolToSmiles(obj.parents[-1].molecule, canonical=True)
                        if any(smile in x for x in reactants):
                            pass
                        else:
                            with open(RLfiledir,'a') as f:
                                f.write(smile+'\n')
                            reactants.append(smile)
                    
            elif file.endswith('.pickle') and fnmatch.fnmatch(current_dir_name, "Rxn_42"):
                filepath=os.path.join(dirpath,file)
                relative_path = os.path.relpath(filepath, path)
                # picklefile=open(filepath,'rb')
                with open(filepath, 'rb') as f:
                    obj = pickle.load(f)
                    if hasattr(obj,'Ea'):
                        if Descriptors.ExactMolWt(obj.molecule)>0:
                            products.append(obj)
                            # Store product info with source path
                            product_info.append({
                                'molecule': obj,
                                'relative_path': relative_path,
                                'reaction_type': 'Rxn_42'
                            })
                        smile=Chem.MolToSmiles(obj.parents[-1].molecule, canonical=True)
                        if any(smile in x for x in reactants):
                            pass
                        else:
                            with open(RLfiledir,'a') as f:
                                f.write(smile+'\n')
                            reactants.append(smile)
                    
            elif file.endswith('.pickle') and fnmatch.fnmatch(current_dir_name, "Rxn_43"):
                filepath=os.path.join(dirpath,file)
                relative_path = os.path.relpath(filepath, path)
                # picklefile=open(filepath,'rb')
                
                with open(filepath, 'rb') as f:
                    obj = pickle.load(f)
                    if hasattr(obj,'Ea'):
                        products.append(obj)
                        # Store product info with source path
                        product_info.append({
                            'molecule': obj,
                            'relative_path': relative_path,
                            'reaction_type': 'Rxn_43'
                        })
                        smile=Chem.MolToSmiles(obj.parents[-1].molecule, canonical=True)
                        if any(smile in x for x in reactants):
                            pass
                        else:
                            with open(RLfiledir,'a') as f:
                                f.write(smile+'\n')
                            reactants.append(smile)

    unique_mols = []
    duplicate_mols = []
    parent_mols=[]
    unique_radical_mols = []
    seen_canonical_smiles = {}  # Changed to dict to store canonical_smiles -> mol mapping
    parent_canonical_smiles=set()
    
    # Create a mapping from molecule objects to their source info
    mol_to_info = {}
    for info in product_info:
        mol_to_info[info['molecule']] = info

    for mol in parent:
        # Generate canonical SMILES
        canonical_smiles = Chem.MolToSmiles(mol.molecule, canonical=True)
         
        parent_canonical_smiles.add(canonical_smiles)
    
    for mol in products:
        # Generate canonical SMILES
        canonical_smiles = Chem.MolToSmiles(mol.molecule, canonical=True)
        
        if canonical_smiles in seen_canonical_smiles:
            # Compare Ea values and keep the one with lower Ea
            existing_mol = seen_canonical_smiles[canonical_smiles]
            if hasattr(mol, 'Ea') and hasattr(existing_mol, 'Ea'):
                if mol.Ea < existing_mol.Ea:
                    # Remove the existing molecule from unique_mols and add to duplicates
                    if existing_mol in unique_mols:
                        unique_mols.remove(existing_mol)
                        duplicate_mols.append(existing_mol)
                    # Update with the new molecule with lower Ea
                    seen_canonical_smiles[canonical_smiles] = mol
                    unique_mols.append(mol)
                else:
                    # Keep existing molecule, add current one to duplicates
                    duplicate_mols.append(mol)
            else:
                # If Ea attribute is missing, treat as duplicate
                duplicate_mols.append(mol)
        # elif canonical_smiles in parent_canonical_smiles:
        #     parent_mols.append(mol)
        else: 
            unique_mols.append(mol)
            seen_canonical_smiles[canonical_smiles] = mol

    # Now process unique_mols to separate radicals and stable products
    for mol in unique_mols:
        radExist=False
        for atom in mol.molecule.GetAtoms():
            if atom.GetNumRadicalElectrons()>0:
                radExist=True
                unique_radical_mols.append(mol)
                break
                
        if radExist==False:
            stableProducts.append(mol)
    
    folPath=os.path.join(path,'Products_CCSD(T)')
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
    
    radProdFile='Rad_products.pickle'
    filepath=os.path.join(prodDir,radProdFile)
    with open(filepath, 'wb') as f:
        for product in unique_radical_mols:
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
    
    # generateMolImages([product.molecule for product in products], os.path.join(prodDir,"Allprod_grid.png"), molsPerRow=3, subImgSize=(500, 600))
    # # generateMolImages([dupe.molecule for dupe in duplicate_mols], os.path.join(prodDir,"dupe_grid.png"), molsPerRow=4, subImgSize=(150, 150))
    # generateMolImages([stab for stab in stableProducts], os.path.join(prodDir,"StabProd_grid.png"), molsPerRow=3, subImgSize=(500, 600))
    # generateMolImages([uniq.molecule for uniq in unique_mols], os.path.join(prodDir,"UniProd_grid.png"), molsPerRow=3, subImgSize=(500, 600))
    # generateMolImages([product for product in unique_radical_mols], os.path.join(prodDir,"RadProd_grid.png"), molsPerRow=3, subImgSize=(500, 600))

    # Create text file with product information
    product_info_file = os.path.join(prodDir, "product_details.txt")
    with open(product_info_file, 'w') as f:
        f.write("Product Information Summary\n")
        f.write("=" * 50 + "\n\n")
        
        # All Products
        f.write("ALL PRODUCTS:\n")
        f.write("-" * 30 + "\n")
        for i, product in enumerate(products, 1):
            canonical_smiles = Chem.MolToSmiles(product.molecule, canonical=True)
            info = mol_to_info.get(product, {})
            f.write(f"{i}. SMILES: {canonical_smiles}\n")
            f.write(f"   Ea: {getattr(product, 'Ea', 'N/A')}\n")
            f.write(f"   DeltaE: {getattr(product, 'deltaE', 'N/A')}\n")
            f.write(f"   RDS: {getattr(product, 'rds', 'N/A')}\n")
            f.write(f"   Source Path: {info.get('relative_path', 'N/A')}\n")
            f.write(f"   Reaction Type: {info.get('reaction_type', 'N/A')}\n")
            f.write(f"   Molecular Weight: {Descriptors.ExactMolWt(product.molecule):.2f}\n\n")
        
        # Unique Products
        f.write("\nUNIQUE PRODUCTS (Lowest Ea):\n")
        f.write("-" * 30 + "\n")
        for i, product in enumerate(unique_mols, 1):
            canonical_smiles = Chem.MolToSmiles(product.molecule, canonical=True)
            info = mol_to_info.get(product, {})
            f.write(f"{i}. SMILES: {canonical_smiles}\n")
            f.write(f"   Ea: {getattr(product, 'Ea', 'N/A')}\n")
            f.write(f"   DeltaE: {getattr(product, 'deltaE', 'N/A')}\n")
            f.write(f"   RDS: {getattr(product, 'rds', 'N/A')}\n")
            f.write(f"   Source Path: {info.get('relative_path', 'N/A')}\n")
            f.write(f"   Reaction Type: {info.get('reaction_type', 'N/A')}\n")
            f.write(f"   Molecular Weight: {Descriptors.ExactMolWt(product.molecule):.2f}\n\n")
        
        # Stable Products
        f.write("\nSTABLE PRODUCTS (No Radicals):\n")
        f.write("-" * 30 + "\n")
        for i, product in enumerate(stableProducts, 1):
            canonical_smiles = Chem.MolToSmiles(product.molecule, canonical=True)
            info = mol_to_info.get(product, {})
            f.write(f"{i}. SMILES: {canonical_smiles}\n")
            f.write(f"   Ea: {getattr(product, 'Ea', 'N/A')}\n")
            f.write(f"   DeltaE: {getattr(product, 'deltaE', 'N/A')}\n")
            f.write(f"   RDS: {getattr(product, 'rds', 'N/A')}\n")
            f.write(f"   Source Path: {info.get('relative_path', 'N/A')}\n")
            f.write(f"   Reaction Type: {info.get('reaction_type', 'N/A')}\n")
            f.write(f"   Molecular Weight: {Descriptors.ExactMolWt(product.molecule):.2f}\n\n")
        
        # Radical Products
        f.write("\nRADICAL PRODUCTS:\n")
        f.write("-" * 30 + "\n")
        for i, product in enumerate(unique_radical_mols, 1):
            canonical_smiles = Chem.MolToSmiles(product.molecule, canonical=True)
            info = mol_to_info.get(product, {})
            f.write(f"{i}. SMILES: {canonical_smiles}\n")
            f.write(f"   Ea: {getattr(product, 'Ea', 'N/A')}\n")
            f.write(f"   DeltaE: {getattr(product, 'deltaE', 'N/A')}\n")
            f.write(f"   RDS: {getattr(product, 'rds', 'N/A')}\n")
            f.write(f"   Source Path: {info.get('relative_path', 'N/A')}\n")
            f.write(f"   Reaction Type: {info.get('reaction_type', 'N/A')}\n")
            f.write(f"   Molecular Weight: {Descriptors.ExactMolWt(product.molecule):.2f}\n\n")
        
        # Duplicate Products
        f.write("\nDUPLICATE PRODUCTS (Higher Ea values):\n")
        f.write("-" * 30 + "\n")
        for i, product in enumerate(duplicate_mols, 1):
            canonical_smiles = Chem.MolToSmiles(product.molecule, canonical=True)
            info = mol_to_info.get(product, {})
            f.write(f"{i}. SMILES: {canonical_smiles}\n")
            f.write(f"   Ea: {getattr(product, 'Ea', 'N/A')}\n")
            f.write(f"   DeltaE: {getattr(product, 'deltaE', 'N/A')}\n")
            f.write(f"   RDS: {getattr(product, 'rds', 'N/A')}\n")
            f.write(f"   Source Path: {info.get('relative_path', 'N/A')}\n")
            f.write(f"   Reaction Type: {info.get('reaction_type', 'N/A')}\n")
            f.write(f"   Molecular Weight: {Descriptors.ExactMolWt(product.molecule):.2f}\n\n")
        
        # Summary statistics
        f.write("\nSUMMARY STATISTICS:\n")
        f.write("-" * 30 + "\n")
        f.write(f"Total products found: {len(products)}\n")
        f.write(f"Unique products (lowest Ea): {len(unique_mols)}\n")
        f.write(f"Stable products: {len(stableProducts)}\n")
        f.write(f"Radical products: {len(unique_radical_mols)}\n")
        f.write(f"Duplicate products: {len(duplicate_mols)}\n")
        
        # Reaction type distribution
        rxn_types = {}
        for info in product_info:
            rxn_type = info.get('reaction_type', 'Unknown')
            rxn_types[rxn_type] = rxn_types.get(rxn_type, 0) + 1
        
        f.write(f"\nReaction type distribution:\n")
        for rxn_type, count in rxn_types.items():
            f.write(f"  {rxn_type}: {count} products\n")

    os.chdir('../')
    
    return products, unique_mols, stableProducts, duplicate_mols

cfg = load_config()
# Defaults to the most recently created generation; pass a different
# iteration number to iteration_dir(cfg, n) below to process an older one.
base_path = iteration_dir(cfg, next_iteration_number(cfg) - 1)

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