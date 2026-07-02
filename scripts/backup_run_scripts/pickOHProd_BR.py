import os
from rdkit import Chem
import fnmatch
import pickle
from rdkit.Chem import Draw
from atmospheric_reactions.drawMolLineage import getLineage
from pathlib import Path
from rdkit.Chem import Descriptors
import csv
import pandas as pd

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

def prepareOHIterProduct_BranchingRatio(path, branching_ratio_cutoff=10.0):
    """
    Process products from Iteration-1, Iteration-2, and Iteration-3 folders.
    For all iterations: Use branching ratio values to filter heavy atom indices for non-radical parents.
    For Iteration-2 and Iteration-3: Check if parent exists in previous iteration's products first.
    For radical parents: Skip branching ratio check and process directly.
    
    Parameters:
    - path: Base path to search for iteration folders
    - branching_ratio_cutoff: Minimum branching ratio percentage (default: 10.0%)
    
    Returns:
    - Dictionary containing all products from each iteration
    """
    # Create a directory to save products and images
    output_dir = os.path.join(path, "OH_Products_BR_CCSDt")
    if not os.path.exists(output_dir):
        os.makedirs(output_dir)
        print(f"Created output directory: {output_dir}")
    
    iteration_products = {1: [], 2: [], 3: []}
    iteration_product_smiles = {1: set(), 2: set(), 3: set()}
    iteration_product_details = {1: [], 2: [], 3: []}  # Store detailed info including branching ratios
    
    # Process Iteration-1 folder with branching ratio filtering
    iteration_folder = "Iteration-1"
    iteration_path = os.path.join(path, iteration_folder)
    
    if os.path.exists(iteration_path):
        print(f"\nProcessing {iteration_folder}...")
        
        # First, determine which heavy atom indices to process based on branching ratio values
        heavy_atom_indices_to_process = {}  # Maps heavy_atom_index to branching_ratio
        branching_ratio_file = os.path.join(iteration_path, "branching_ratios.csv")
        
        if os.path.exists(branching_ratio_file):
            print(f"Found branching ratios file: {branching_ratio_file}")
            try:
                df = pd.read_csv(branching_ratio_file)
                
                for _, row in df.iterrows():
                    try:
                        heavy_atom_index = int(row['heavy_atom_index'])
                        branching_ratio = float(row['branching_ratio'])
                        
                        if branching_ratio >= branching_ratio_cutoff:
                            heavy_atom_indices_to_process[heavy_atom_index] = branching_ratio
                            print(f"Heavy atom index {heavy_atom_index} has branching ratio {branching_ratio}% >= cutoff {branching_ratio_cutoff}%")
                    except (ValueError, KeyError) as e:
                        print(f"Error processing row in branching ratio file: {row}, error: {e}")
            except Exception as e:
                print(f"Error reading branching ratios file: {e}")
        else:
            print(f"Warning: No branching_ratios.csv found in {iteration_path}")
        
        # Process each heavy atom index folder (mapped to Attack_index folders)
        for heavy_atom_index, branching_ratio in heavy_atom_indices_to_process.items():
            # FIXED: Changed to Attack_index_ (capital A) to match your folder structure
            attack_folder = os.path.join(iteration_path, f"Attack_index_{heavy_atom_index}")
            
            if not os.path.exists(attack_folder):
                print(f"Attack_index_{heavy_atom_index} folder not found, skipping...")
                continue

            print(f"Processing Attack_index_{heavy_atom_index} (branching ratio: {branching_ratio}%)...")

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
                                            
                                            # Store detailed info
                                            iteration_product_details[1].append({
                                                'product': obj,
                                                'heavy_atom_index': heavy_atom_index,
                                                'branching_ratio': branching_ratio,
                                                'smiles': smile
                                            })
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
        
        # Find all Reactant_* directories
        reactant_dirs = [d for d in os.listdir(iteration_path) 
                        if os.path.isdir(os.path.join(iteration_path, d)) and d.startswith('Reactant_')]
        
        for reactant_dir_name in sorted(reactant_dirs):
            reactant_path = os.path.join(iteration_path, reactant_dir_name)
            parent_file = os.path.join(reactant_path, "parent.pickle")
            
            if not os.path.exists(parent_file):
                print(f"No parent.pickle found in {reactant_dir_name}, skipping...")
                continue
            
            try:
                # Check if parent exists in previous iteration's products
                with open(parent_file, 'rb') as f:
                    parent = pickle.load(f)
                
                if not hasattr(parent, 'molecule'):
                    print(f"Parent from {reactant_dir_name} has no molecule attribute, skipping...")
                    continue
                
                parent_smile = Chem.MolToSmiles(parent.molecule, canonical=True)
                
                # Check if this parent is in the previous iteration's products
                if parent_smile not in iteration_product_smiles[iteration-1]:
                    print(f"Parent from {reactant_dir_name} not found in previous iteration products, skipping...")
                    continue
                
                print(f"Processing {reactant_dir_name} (parent found in previous iteration)")
                
                # Check if parent is a radical
                is_radical = False
                for atom in parent.molecule.GetAtoms():
                    if atom.GetNumRadicalElectrons() > 0:
                        is_radical = True
                        break
                
                if is_radical:
                    print(f"  Parent is a radical molecule, skipping branching ratio check and processing directly...")
                    
                    # Collect products from all Attack_index folders under this radical parent
                    for entry in os.listdir(reactant_path):
                        entry_path = os.path.join(reactant_path, entry)
                        
                        # FIXED: Changed to Attack_index_ (capital A) to match your folder structure
                        if os.path.isdir(entry_path) and entry.startswith('Attack_index_'):
                            # Extract the heavy atom index from folder name
                            try:
                                heavy_atom_index = int(entry.split('_')[-1])
                            except ValueError:
                                continue
                            
                            # Walk through Rxn folders
                            for dirpath, _, filenames in os.walk(entry_path):
                                current_dir_name = os.path.basename(dirpath)
                                
                                if any(current_dir_name.startswith(f"Rxn_4{i}") for i in ['', '1', '2', '3']):
                                    for file in filenames:
                                        if file.endswith('.pickle'):
                                            product_file = os.path.join(dirpath, file)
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
                                                            
                                                            # Store detailed info (no branching ratio for radicals)
                                                            iteration_product_details[iteration].append({
                                                                'product': obj,
                                                                'heavy_atom_index': heavy_atom_index,
                                                                'branching_ratio': None,  # N/A for radicals
                                                                'smiles': smile,
                                                                'is_radical_parent': True
                                                            })
                                            except Exception as e:
                                                print(f"Error processing file {product_file}: {e}")
                else:
                    print(f"  Parent is a non-radical molecule, applying branching ratio check...")
                    
                    # Check for branching ratios file in the reactant directory
                    branching_ratio_file = os.path.join(reactant_path, "branching_ratios.csv")
                    heavy_atom_indices_to_process = {}
                    
                    if os.path.exists(branching_ratio_file):
                        print(f"  Found branching ratios file: {branching_ratio_file}")
                        try:
                            df = pd.read_csv(branching_ratio_file)
                            
                            for _, row in df.iterrows():
                                try:
                                    heavy_atom_index = int(row['heavy_atom_index'])
                                    branching_ratio = float(row['branching_ratio'])
                                    
                                    if branching_ratio >= branching_ratio_cutoff:
                                        heavy_atom_indices_to_process[heavy_atom_index] = branching_ratio
                                        print(f"    Heavy atom index {heavy_atom_index} has branching ratio {branching_ratio}% >= cutoff {branching_ratio_cutoff}%")
                                except (ValueError, KeyError) as e:
                                    print(f"    Error processing row in branching ratio file: {row}, error: {e}")
                        except Exception as e:
                            print(f"  Error reading branching ratios file: {e}")
                    else:
                        print(f"  No branching_ratios.csv found in {reactant_path}, skipping this parent...")
                        continue
                    
                    # Process each heavy atom index folder
                    for heavy_atom_index, branching_ratio in heavy_atom_indices_to_process.items():
                        # FIXED: Changed to Attack_index_ (capital A) to match your folder structure
                        attack_folder = os.path.join(reactant_path, f"Attack_index_{heavy_atom_index}")
                        
                        if not os.path.exists(attack_folder):
                            print(f"    Attack_index_{heavy_atom_index} folder not found in {reactant_path}, skipping...")
                            continue
                        
                        print(f"    Processing Attack_index_{heavy_atom_index} (branching ratio: {branching_ratio}%)...")
                        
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
                                                        
                                                        # Store detailed info
                                                        iteration_product_details[iteration].append({
                                                            'product': obj,
                                                            'heavy_atom_index': heavy_atom_index,
                                                            'branching_ratio': branching_ratio,
                                                            'smiles': smile,
                                                            'is_radical_parent': False
                                                        })
                                        except Exception as e:
                                            print(f"    Error processing file {product_file}: {e}")
            except Exception as e:
                print(f"Error processing parent file {parent_file}: {e}")
    
    # After collecting all products, save them to files and generate images
    print("\nSaving products and generating images...")
    
    # Save all products to pickle files and generate summaries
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
            
            # Generate consolidated CSV file with product information including branching ratios
            csv_path = os.path.join(iter_dir, "products_summary.csv")
            with open(csv_path, 'w', newline='') as csvfile:
                fieldnames = ['SMILES', 'Molecular_Weight', 'Ea', 'deltaE', 'RDS', 
                             'Heavy_Atom_Index', 'Branching_Ratio', 'Is_Radical_Parent']
                writer = csv.DictWriter(csvfile, fieldnames=fieldnames)
                writer.writeheader()
                
                for detail in iteration_product_details[iter_num]:
                    try:
                        prod = detail['product']
                        row = {
                            'SMILES': detail['smiles'],
                            'Molecular_Weight': Descriptors.ExactMolWt(prod.molecule),
                            'Ea': getattr(prod, 'Ea', 'N/A'),
                            'deltaE': getattr(prod, 'deltaE', 'N/A'),
                            'RDS': getattr(prod, 'rds', 'N/A'),
                            'Heavy_Atom_Index': detail['heavy_atom_index'],
                            'Branching_Ratio': detail['branching_ratio'] if detail['branching_ratio'] is not None else 'N/A (Radical)',
                            'Is_Radical_Parent': detail.get('is_radical_parent', False)
                        }
                        writer.writerow(row)
                    except Exception as e:
                        print(f"Error writing product to CSV: {e}")
            
            print(f"Generated products summary: {csv_path}")
            
            # Generate branching ratio distribution summary
            branching_ratios_summary = os.path.join(iter_dir, "branching_ratio_distribution.txt")
            with open(branching_ratios_summary, 'w') as f:
                f.write(f"Branching Ratio Distribution for Iteration-{iter_num}\n")
                f.write(f"{'='*60}\n\n")
                
                # Separate radical and non-radical products
                radical_products = [d for d in iteration_product_details[iter_num] 
                                   if d.get('is_radical_parent', False)]
                non_radical_products = [d for d in iteration_product_details[iter_num] 
                                       if not d.get('is_radical_parent', False)]
                
                f.write(f"Total products: {len(iteration_product_details[iter_num])}\n")
                f.write(f"  - From radical parents: {len(radical_products)}\n")
                f.write(f"  - From non-radical parents: {len(non_radical_products)}\n\n")
                
                if non_radical_products:
                    branching_ratios = [d['branching_ratio'] for d in non_radical_products 
                                       if d['branching_ratio'] is not None]
                    if branching_ratios:
                        import numpy as np
                        f.write(f"Branching Ratio Statistics (non-radical products):\n")
                        f.write(f"  Min: {min(branching_ratios):.2f}%\n")
                        f.write(f"  Max: {max(branching_ratios):.2f}%\n")
                        f.write(f"  Mean: {np.mean(branching_ratios):.2f}%\n")
                        f.write(f"  Median: {np.median(branching_ratios):.2f}%\n")
                        f.write(f"  Std Dev: {np.std(branching_ratios):.2f}%\n")
            
            print(f"Generated branching ratio distribution: {branching_ratios_summary}")
    
    print("\n" + "="*60)
    print("Summary:")
    print("="*60)
    for iter_num in range(1, 4):
        print(f"Iteration-{iter_num}:")
        print(f"  Total products: {len(iteration_products[iter_num])}")
        radical_count = sum(1 for d in iteration_product_details[iter_num] 
                           if d.get('is_radical_parent', False))
        non_radical_count = len(iteration_product_details[iter_num]) - radical_count
        print(f"    - From radical parents: {radical_count}")
        print(f"    - From non-radical parents: {non_radical_count}")
    print("="*60)
    
    return {
        "iteration1_products": iteration_products[1],
        "iteration2_products": iteration_products[2],
        "iteration3_products": iteration_products[3],
        "iteration1_details": iteration_product_details[1],
        "iteration2_details": iteration_product_details[2],
        "iteration3_details": iteration_product_details[3],
        "output_directory": output_dir
    }

if __name__ == "__main__":
    # Example usage
    base_path = "/home/paraspb/Atmospheric/Atmospheric-Reactions/codes/main/Pentane-test"
    branching_ratio_cutoff_value = 20.0  # Minimum branching ratio percentage
    
    print("="*70)
    print("OH Product Selection using Branching Ratios")
    print("="*70)
    print(f"Base path: {base_path}")
    print(f"Branching ratio cutoff: {branching_ratio_cutoff_value}%")
    print("="*70)
    
    results = prepareOHIterProduct_BranchingRatio(base_path, branching_ratio_cutoff=branching_ratio_cutoff_value)
    
    print(f"\nProducts processed and saved in: {results['output_directory']}")
    print(f"Iteration-1 products: {len(results['iteration1_products'])}")
    print(f"Iteration-2 products: {len(results['iteration2_products'])}")
    print(f"Iteration-3 products: {len(results['iteration3_products'])}")