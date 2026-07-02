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

def prepareOHIterProduct(path, BDE_cutoff=-15):
    """
    Process products from Iteration-1, Iteration-2, and Iteration-3 folders.
    For all iterations: Use BDE values to filter attack indices for non-radical parents.
    For Iteration-2 and Iteration-3: Check if parent exists in previous iteration's products first.
    For radical parents: Skip BDE check and process directly.
    
    Parameters:
    - path: Base path to search for iteration folders
    - BDE_cutoff: Bond dissociation energy cutoff (kcal/mol)
    
    Returns:
    - Dictionary containing all products from each iteration
    """
    import os
    from rdkit import Chem
    import pickle
    from rdkit.Chem import Descriptors
    import csv
    from rdkit.Chem import Draw
    from pathlib import Path
    
    # Create a directory to save products and images
    output_dir = os.path.join(path, "OH_Products")
    if not os.path.exists(output_dir):
        os.makedirs(output_dir)
        print(f"Created output directory: {output_dir}")
    
    iteration_products = {1: [], 2: [], 3: []}
    iteration_product_smiles = {1: set(), 2: set(), 3: set()}
    
    # Process Iteration-1 folder with BDE filtering
    iteration_folder = "Iteration-1"
    iteration_path = os.path.join(path, iteration_folder)
    
    if os.path.exists(iteration_path):
        print(f"\nProcessing {iteration_folder}...")
        
        # First, determine which attack indices to process based on BDE values
        attack_indices_to_process = []
        bde_file = os.path.join(iteration_path, "bde_values.csv")
        
        if os.path.exists(bde_file):
            print(f"Found BDE values file: {bde_file}")
            with open(bde_file, 'r') as f:
                reader = csv.DictReader(f)
                for row in reader:
                    try:
                        attack_index = int(row['Attack_Index'])
                        bde_value = float(row['BDE_Enthalpy_kcal_mol'])
                        
                        if bde_value < BDE_cutoff:
                            attack_indices_to_process.append(attack_index)
                            print(f"Attack index {attack_index} has BDE {bde_value} kcal/mol < cutoff {BDE_cutoff}")
                    except (ValueError, KeyError) as e:
                        print(f"Error processing row in BDE file: {row}, error: {e}")
        
        # Process each attack index folder
        for attack_index in attack_indices_to_process:
            attack_folder = os.path.join(iteration_path, f"Attack_index_{attack_index}")
            
            if not os.path.exists(attack_folder):
                print(f"Attack_index_{attack_index} folder not found, skipping...")
                continue
            
            # Walk through all subdirectories in this attack folder
            for dirpath, _, filenames in os.walk(attack_folder):
                current_dir_name = os.path.basename(dirpath)
                
                # Check for products in Rxn_4* folders (Rxn_41, Rxn_42, Rxn_43, Rxn_4)
                if any(current_dir_name.startswith(f"Rxn_4{i}") for i in ['', '1', '2', '3']):
                    for file in filenames:
                        if file.endswith('.pickle'):
                            filepath = os.path.join(dirpath, file)
                            try:
                                with open(filepath, 'rb') as f:
                                    obj = pickle.load(f)
                                    
                                    # Filter products that have Ea attribute and valid molecular weight
                                    if hasattr(obj, 'Ea') and hasattr(obj, 'molecule'):
                                        if Descriptors.ExactMolWt(obj.molecule) > 0:
                                            iteration_products[1].append(obj)
                                            
                                            # Add to SMILES set for future parent checking
                                            smile = Chem.MolToSmiles(obj.molecule, canonical=True)
                                            iteration_product_smiles[1].add(smile)
                            except Exception as e:
                                print(f"Error processing file {filepath}: {e}")
    
    # Process Iteration-2 and Iteration-3 folders
    for iteration in range(2, 4):
        iteration_folder = f"Iteration-{iteration}"
        iteration_path = os.path.join(path, iteration_folder)
        
        if not os.path.exists(iteration_path):
            print(f"{iteration_folder} not found, skipping...")
            continue
            
        print(f"\nProcessing {iteration_folder}...")
        
        # Find all parent.pickle files in the iteration folder
        for dirpath, dirnames, filenames in os.walk(iteration_path):
            if "parent.pickle" in filenames:
                parent_file = os.path.join(dirpath, "parent.pickle")
                parent_dir = os.path.dirname(parent_file)
                
                try:
                    # Check if parent exists in previous iteration's products
                    with open(parent_file, 'rb') as f:
                        parent = pickle.load(f)
                    
                    if hasattr(parent, 'molecule'):
                        parent_smile = Chem.MolToSmiles(parent.molecule, canonical=True)
                        
                        # Check if this parent is in the previous iteration's products
                        if parent_smile not in iteration_product_smiles[iteration-1]:
                            print(f"Parent from {parent_dir} not found in previous iteration products, skipping...")
                            continue
                        
                        print(f"Processing parent from {parent_dir} (found in previous iteration)")
                        
                        # Check if parent is a radical
                        is_radical = False
                        for atom in parent.molecule.GetAtoms():
                            if atom.GetNumRadicalElectrons() > 0:
                                is_radical = True
                                break
                        
                        if is_radical:
                            print(f"Parent is a radical molecule, skipping BDE check and processing directly...")
                            
                            # Collect products from Rxn_4* folders under this radical parent
                            for entry in os.listdir(parent_dir):
                                rxn_path = os.path.join(parent_dir, entry)
                                if os.path.isdir(rxn_path) and any(entry.startswith(f"Rxn_4{i}") for i in ['', '1', '2', '3']):
                                    # Collect products from this Rxn folder
                                    for rdirpath, _, rfilenames in os.walk(rxn_path):
                                        for file in rfilenames:
                                            if file.endswith('.pickle'):
                                                product_file = os.path.join(rdirpath, file)
                                                try:
                                                    with open(product_file, 'rb') as f:
                                                        obj = pickle.load(f)
                                                        
                                                        # Filter products with Ea and valid molecular weight
                                                        if hasattr(obj, 'Ea') and hasattr(obj, 'molecule'):
                                                            if Descriptors.ExactMolWt(obj.molecule) > 0:
                                                                iteration_products[iteration].append(obj)
                                                                
                                                                # Add to SMILES set for future parent checking
                                                                smile = Chem.MolToSmiles(obj.molecule, canonical=True)
                                                                iteration_product_smiles[iteration].add(smile)
                                                except Exception as e:
                                                    print(f"Error processing file {product_file}: {e}")
                        else:
                            print(f"Parent is a non-radical molecule, applying BDE check...")
                            
                            # Check for BDE values file in the parent directory
                            bde_file = os.path.join(parent_dir, "bde_values.csv")
                            attack_indices_to_process = []
                            
                            if os.path.exists(bde_file):
                                print(f"Found BDE values file: {bde_file}")
                                with open(bde_file, 'r') as f:
                                    reader = csv.DictReader(f)
                                    for row in reader:
                                        try:
                                            attack_index = int(row['Attack_Index'])
                                            bde_value = float(row['BDE_Enthalpy_kcal_mol'])
                                            
                                            if bde_value < BDE_cutoff:
                                                attack_indices_to_process.append(attack_index)
                                                print(f"Attack index {attack_index} has BDE {bde_value} kcal/mol < cutoff {BDE_cutoff}")
                                        except (ValueError, KeyError) as e:
                                            print(f"Error processing row in BDE file: {row}, error: {e}")
                            else:
                                print(f"No BDE values file found in {parent_dir}, skipping this parent...")
                                continue
                            
                            # Process each attack index folder
                            for attack_index in attack_indices_to_process:
                                attack_folder = os.path.join(parent_dir, f"Attack_index_{attack_index}")
                                
                                if not os.path.exists(attack_folder):
                                    print(f"Attack_index_{attack_index} folder not found in {parent_dir}, skipping...")
                                    continue
                                
                                # Walk through all subdirectories in this attack folder
                                for adirpath, _, afilenames in os.walk(attack_folder):
                                    current_dir_name = os.path.basename(adirpath)
                                    
                                    # Check for products in Rxn_4* folders
                                    if any(current_dir_name.startswith(f"Rxn_4{i}") for i in ['', '1', '2', '3']):
                                        for file in afilenames:
                                            if file.endswith('.pickle'):
                                                product_file = os.path.join(adirpath, file)
                                                try:
                                                    with open(product_file, 'rb') as f:
                                                        obj = pickle.load(f)
                                                        
                                                        # Filter products with Ea and valid molecular weight
                                                        if hasattr(obj, 'Ea') and hasattr(obj, 'molecule'):
                                                            if Descriptors.ExactMolWt(obj.molecule) > 0:
                                                                iteration_products[iteration].append(obj)
                                                                
                                                                # Add to SMILES set for future parent checking
                                                                smile = Chem.MolToSmiles(obj.molecule, canonical=True)
                                                                iteration_product_smiles[iteration].add(smile)
                                                except Exception as e:
                                                    print(f"Error processing file {product_file}: {e}")
                except Exception as e:
                    print(f"Error processing parent file {parent_file}: {e}")
    
    # After collecting all products, save them to files and generate images
    print("\nSaving products and generating images...")
    
    # Save all products to pickle files
    for iter_num in range(1, 4):
        if iteration_products[iter_num]:
            # Create iteration-specific directory
            iter_dir = os.path.join(output_dir, f"Iteration-{iter_num}")
            if not os.path.exists(iter_dir):
                os.makedirs(iter_dir)
            
            # Save all products to a pickle file
            products_file = os.path.join(iter_dir, f"AllProducts.pickle")
            with open(products_file, 'wb') as f:
                for product in iteration_products[iter_num]:
                    pickle.dump(product, f)
            print(f"Saved {len(iteration_products[iter_num])} products to {products_file}")
            
            # Generate images for products (in batches if there are many)
            max_mols_per_image = 16
            products_list = iteration_products[iter_num]
            
            # Generate images in batches
            for i in range(0, len(products_list), max_mols_per_image):
                batch = products_list[i:i+max_mols_per_image]
                batch_num = i // max_mols_per_image + 1
                
                # Filter out products that might cause issues with image generation
                valid_products = []
                for prod in batch:
                    try:
                        # Validate molecule
                        if prod.molecule is not None and Descriptors.ExactMolWt(prod.molecule) > 0:
                            valid_products.append(prod)
                    except Exception as e:
                        print(f"Skipping product due to error: {e}")
                
                if valid_products:
                    image_path = os.path.join(iter_dir, f"products_batch_{batch_num}.png")
                    try:
                        # Generate legends with energetics information
                        legends = []
                        for prod in valid_products:
                            legend = f"Ea: {getattr(prod, 'Ea', 'N/A')}"
                            if hasattr(prod, 'deltaE'):
                                legend += f", ΔE: {prod.deltaE}"
                            if hasattr(prod, 'rds'):
                                legend += f", RDS: {prod.rds}"
                            legends.append(legend)
                        
                        # Generate the grid image
                        img = Draw.MolsToGridImage(
                            [prod.molecule for prod in valid_products], 
                            molsPerRow=4, 
                            subImgSize=(300, 300),
                            legends=legends
                        )
                        img.save(image_path)
                        print(f"Generated image: {image_path}")
                    except Exception as e:
                        print(f"Error generating image batch {batch_num}: {e}")
            
            # Generate consolidated CSV file with product information
            csv_path = os.path.join(iter_dir, "products_summary.csv")
            with open(csv_path, 'w', newline='') as csvfile:
                fieldnames = ['SMILES', 'Molecular_Weight', 'Ea', 'deltaE', 'RDS']
                writer = csv.DictWriter(csvfile, fieldnames=fieldnames)
                writer.writeheader()
                
                for prod in iteration_products[iter_num]:
                    try:
                        row = {
                            'SMILES': Chem.MolToSmiles(prod.molecule, canonical=True),
                            'Molecular_Weight': Descriptors.ExactMolWt(prod.molecule),
                            'Ea': getattr(prod, 'Ea', 'N/A'),
                            'deltaE': getattr(prod, 'deltaE', 'N/A'),
                            'RDS': getattr(prod, 'rds', 'N/A')
                        }
                        writer.writerow(row)
                    except Exception as e:
                        print(f"Error writing product to CSV: {e}")
            
            print(f"Generated products summary: {csv_path}")
    
    print("\nSummary:")
    for iter_num in range(1, 4):
        print(f"Iteration-{iter_num}:")
        print(f"  Total products: {len(iteration_products[iter_num])}")
    
    return {
        "iteration1_products": iteration_products[1],
        "iteration2_products": iteration_products[2],
        "iteration3_products": iteration_products[3],
        "output_directory": output_dir
    }

if __name__ == "__main__":
    # Example usage
    base_path = "/home/paraspb/Atmospheric/Alkane_Oxidation_Process/Automated_Data/isoPentane/"  # Replace with your actual path
    BDE_cutoff_value = -14  # Example BDE cutoff value
    results = prepareOHIterProduct(base_path, BDE_cutoff=BDE_cutoff_value)
    
    print(f"Products processed and saved in: {results['output_directory']}")
    print(f"Iteration-1 products: {len(results['iteration1_products'])}")
    print(f"Iteration-2 products: {len(results['iteration2_products'])}")
    print(f"Iteration-3 products: {len(results['iteration3_products'])}")