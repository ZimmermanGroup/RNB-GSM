import os
import fnmatch
import pickle
from rdkit import Chem
from rdkit.Chem import AllChem
import pandas as pd
import re
from mechGen import MechGenClient


def generate_smiles_from_molecule(mol):
    """
    Generate canonical SMILES from RDKit molecule.
    Removes explicit hydrogens to ensure clean SMILES for MechGen.
    """
    # Remove explicit hydrogens if present
    mol_no_h = Chem.RemoveHs(mol)
    # Generate canonical SMILES
    return Chem.MolToSmiles(mol_no_h)


def convert_mechgen_smiles_to_rdkit(mechgen_smiles):
    """
    Convert MechGen's SMILES format to standard RDKit SMILES.
    
    MechGen uses non-standard notation:
    - Dashes between atoms: CH3-CH2-CH3
    - [.] for radical notation: CH3-CH[.]-CH3 or CH3-CH2. or CO.
    - Explicit CH3, CH2, CH groups
    - CHO for aldehyde groups
    
    RDKit standard:
    - No dashes: CCC
    - [CH] for radical carbon with 1 H (RDKit automatically adds 1 radical electron)
    - [CH2] for biradical carbon with 2 H (2 radical electrons)
    - [C] for radical carbon with no H
    - C=O for carbonyl groups
    
    Args:
        mechgen_smiles: SMILES string from MechGen
    
    Returns:
        RDKit-compatible SMILES string, or None if conversion fails
    """
    try:
        import re
        
        # Handle radical notations BEFORE removing dashes:
        # 1. Leading dot: .CH2- -> [CH2]-, .CH- -> [CH]-, .C- -> [C]-
        smiles = mechgen_smiles.replace('.CH2-', '[CH2]-')
        smiles = smiles.replace('.CH-', '[CH]-')
        smiles = smiles.replace('.C-', '[C]-')
        
        # Remove all dashes
        smiles = smiles.replace('-', '')
        
        # Handle remaining radical notations AFTER removing dashes:
        # 2. Alkoxy radicals: CH2O. -> C[O], CHO. -> C[O], CH[O.] -> C[O]
        #    We need to handle these before CO. to avoid conflicts
        smiles = smiles.replace('CH2O.', 'C[O]')
        smiles = smiles.replace('CH[O.]', 'C[O]')
        smiles = re.sub(r'(?<!C)CHO\.', 'C[O]', smiles)  # CHO. but not after C (to avoid matching -CHO.)
        
        # 3. Bracket notation: CO[.] -> O=[C] (formyl/acyl radical), CH[.] -> [CH], C[.] -> [C]
        smiles = smiles.replace('CO[.]', 'O=[C]')
        smiles = smiles.replace('CH[.]', '[CH]')
        smiles = smiles.replace('C[.]', '[C]')
        
        # 4. CO. (formyl/acyl radical) -> O=[C]
        smiles = smiles.replace('CO.', 'O=[C]')
        
        # 5. Trailing dot on carbon: CH2. -> [CH2], CH. -> [CH], C. -> [C]
        smiles = smiles.replace('CH2.', '[CH2]')
        smiles = smiles.replace('CH.', '[CH]')
        # C. should only match if not already handled by CO. above
        smiles = re.sub(r'(?<!O)C\.', '[C]', smiles)
        
        # 6. Remove any remaining standalone dots
        smiles = smiles.replace('.', '')
        
        # Handle leading H in aldehyde notation: HCO -> CHO (RDKit doesn't use leading H)
        smiles = re.sub(r'^H(?=C)', '', smiles)  # Remove H at the start if followed by C
        
        # Handle carbonyl groups (both aldehyde and ketone)
        # Special cases for acyl radicals to prevent invalid structures:
        # COO=[C] (from CO-CO.) -> [C](=O)[C]=O
        smiles = smiles.replace('COO=[C]', '[C](=O)[C]=O')
        # CH2O=[C] (from CH2-CO.) -> C[C]=O
        smiles = smiles.replace('CH2O=[C]', 'C[C]=O')
        # CHO=[C] (from CH-CO.) -> [CH][C]=O
        smiles = smiles.replace('CHO=[C]', '[CH][C]=O')
        # CH(...O=[C]...) (from branched acyl radicals) -> C(...[C]=O...)
        # This handles patterns like CH(O=[C]) -> C([C]=O) or CH(CH3)O=[C] -> C(C)[C]=O
        smiles = re.sub(r'CH(\([^)]*O=\[C\][^)]*\))', r'C\1', smiles)
        smiles = smiles.replace('(O=[C])', '([C]=O)')  # Fix the interior
        # Also handle CH(...)O=[C] where O=[C] is outside parentheses
        smiles = re.sub(r'CH(\([^)]+\))O=\[C\]', r'C\1[C]=O', smiles)
        
        # CHO -> C=O (aldehyde)
        smiles = re.sub(r'CHO(?=[($)]|$)', 'C=O', smiles)
        # CO -> C(=O) (ketone) - but only if not already [C]=O from radical
        # Match CO that's not preceded by [
        smiles = re.sub(r'(?<!\[)CO(?!=)', 'C(=O)', smiles)
        
        # Simplify explicit hydrogen notation for non-radical carbons
        # CH3 -> C, CH2 -> C, CH -> C (RDKit infers hydrogens)
        # But only if not already in brackets (radical sites)
        # Also handle OH -> O (RDKit needs implicit H on oxygen)
        smiles = smiles.replace('OH', 'O')  # Do this first
        smiles = smiles.replace('CH3', 'C')
        # For CH2 and CH, only replace if not in brackets
        # Replace CH2 that's not in brackets
        smiles = re.sub(r'(?<!\[)CH2(?!\])', 'C', smiles)
        # Replace CH that's not in brackets
        smiles = re.sub(r'(?<!\[)CH(?!\])', 'C', smiles)
        
        return smiles
        
    except Exception as e:
        print(f"    Error converting MechGen SMILES: {e}")
        return None


def find_radical_position(product_smiles):
    """
    Find the heavy atom index where the radical is located in the product.
    Returns the atom index (0-indexed) of the radical carbon.
    """
    # Convert MechGen SMILES to RDKit format
    rdkit_smiles = convert_mechgen_smiles_to_rdkit(product_smiles)
    if rdkit_smiles is None:
        return None
    
    # Parse product SMILES
    mol = Chem.MolFromSmiles(rdkit_smiles)
    if mol is None:
        print(f"    Warning: Could not parse converted SMILES: {rdkit_smiles}")
        return None
    
    # Find atoms with radical electrons
    for atom in mol.GetAtoms():
        if atom.GetNumRadicalElectrons() > 0:
            # Return the index of the atom with the radical
            return atom.GetIdx()
    
    return None


def match_product_to_parent_index(parent_mol, product_smiles, indices_of_attack):
    """
    Match the product radical position to the parent molecule's heavy atom index.
    
    Strategy:
    1. Convert product radical back to parent by adding H at radical site
    2. Use substructure matching to find atom-to-atom mapping
    3. Identify which parent carbon (from indicesOfAttack) the radical came from
    
    Args:
        parent_mol: RDKit molecule object of the parent
        product_smiles: SMILES of the product radical from MechGen
        indices_of_attack: List of carbon indices from parent.indicesOfAttack (non-equivalent C's)
    
    Returns:
        The carbon index where H was abstracted, or None if not found
    """
    # Convert MechGen SMILES to RDKit format
    rdkit_smiles = convert_mechgen_smiles_to_rdkit(product_smiles)
    if rdkit_smiles is None:
        return None
    
    product_mol = Chem.MolFromSmiles(rdkit_smiles)
    
    if product_mol is None:
        print(f"    Warning: Could not parse product SMILES: {product_smiles} (converted: {rdkit_smiles})")
        return None
    
    # Find which atom has the radical in the product
    radical_atom_idx = None
    for atom in product_mol.GetAtoms():
        if atom.GetNumRadicalElectrons() > 0:
            radical_atom_idx = atom.GetIdx()
            break
    
    if radical_atom_idx is None:
        print(f"    Warning: No radical found in product: {product_smiles}")
        return None
    
    # Convert product back to saturated molecule by removing radical
    # This should give us the same structure as parent
    saturated_product = Chem.RWMol(product_mol)
    saturated_atom = saturated_product.GetAtomWithIdx(radical_atom_idx)
    saturated_atom.SetNumRadicalElectrons(0)
    saturated_product = saturated_product.GetMol()
    
    # Add explicit hydrogens to both molecules for accurate matching
    saturated_product_h = Chem.AddHs(saturated_product)
    parent_mol_h = Chem.AddHs(parent_mol)
    
    # Use substructure matching to find how product maps to parent
    # The product should be a substructure of (or identical to) the parent
    matches = parent_mol_h.GetSubstructMatches(saturated_product_h)
    
    if not matches:
        # Try the reverse - parent as query, product as mol
        matches = saturated_product_h.GetSubstructMatches(parent_mol_h)
        if matches:
            # Invert the mapping (product_idx -> parent_idx becomes parent_idx -> product_idx)
            # We want to know: product atom i maps to which parent atom
            match = matches[0]
            product_to_parent = {product_idx: parent_idx for parent_idx, product_idx in enumerate(match)}
            
            if radical_atom_idx in product_to_parent:
                parent_radical_idx = product_to_parent[radical_atom_idx]
                # Map this back to the original parent (without H)
                # We need to find the corresponding heavy atom index
                parent_heavy_atoms = [atom.GetIdx() for atom in parent_mol.GetAtoms()]
                
                # Find which heavy atom in parent_mol corresponds to this position
                # by checking the atom at this index in parent_mol_h
                if parent_radical_idx < parent_mol.GetNumAtoms():
                    if parent_radical_idx in indices_of_attack:
                        return parent_radical_idx
        
        print(f"    Warning: Could not match product structure to parent")
        return None
    
    # Get the first match (there may be multiple due to symmetry)
    # match is a tuple: (parent_atom_0, parent_atom_1, ...) where index i corresponds to product atom i
    match = matches[0]
    
    # Find which parent atom corresponds to the radical in product
    parent_radical_idx = match[radical_atom_idx]
    
    # This gives us the index in parent_mol_h (with explicit H)
    # We need to map it back to parent_mol (without explicit H) index
    # Heavy atoms maintain the same indices when adding/removing H
    if parent_radical_idx < parent_mol.GetNumAtoms():
        # Check if this index is in indices_of_attack
        if parent_radical_idx in indices_of_attack:
            return parent_radical_idx
        
        # If not directly in indices_of_attack, we need to find which equivalent carbon it represents
        # Strategy: For each carbon in indicesOfAttack, simulate H abstraction and compare with product
        matched_atom = parent_mol.GetAtomWithIdx(parent_radical_idx)
        matched_neighbors = sorted([n.GetSymbol() for n in matched_atom.GetNeighbors() if n.GetSymbol() != 'H'])
        matched_degree = len(matched_neighbors)
        
        # Find all equivalent carbons in indices_of_attack
        equivalent_candidates = []
        for idx in indices_of_attack:
            candidate_atom = parent_mol.GetAtomWithIdx(idx)
            candidate_neighbors = sorted([n.GetSymbol() for n in candidate_atom.GetNeighbors() if n.GetSymbol() != 'H'])
            candidate_degree = len(candidate_neighbors)
            
            if matched_degree == candidate_degree and matched_neighbors == candidate_neighbors:
                equivalent_candidates.append(idx)
        
        if len(equivalent_candidates) == 1:
            # Only one equivalent carbon, use it
            print(f"    Note: Atom {parent_radical_idx} is equivalent to atom {equivalent_candidates[0]} in indicesOfAttack")
            return equivalent_candidates[0]
        elif len(equivalent_candidates) > 1:
            # Multiple equivalent carbons - need to distinguish by comparing product structures
            # For each candidate, simulate H abstraction and compare with actual product
            product_canonical = Chem.MolToSmiles(product_mol)
            
            for idx in equivalent_candidates:
                # Create a product by simulating H abstraction at this position
                # Make sure to use parent without explicit H
                parent_no_h = Chem.RemoveHs(parent_mol)
                
                # Add explicit H, remove one H from the target carbon, then set radical
                test_mol_h = Chem.AddHs(parent_no_h)
                test_mol = Chem.RWMol(test_mol_h)
                
                # Find and remove one H attached to the target carbon
                target_atom = test_mol.GetAtomWithIdx(idx)
                h_to_remove = None
                for neighbor in target_atom.GetNeighbors():
                    if neighbor.GetSymbol() == 'H':
                        h_to_remove = neighbor.GetIdx()
                        break
                
                if h_to_remove is not None:
                    test_mol.RemoveAtom(h_to_remove)
                    # After removing an atom, indices shift if h_to_remove < idx
                    # Adjust the index
                    adjusted_idx = idx if h_to_remove > idx else idx - 1
                    test_atom = test_mol.GetAtomWithIdx(adjusted_idx)
                    test_atom.SetNumRadicalElectrons(1)
                    
                    # Remove all remaining explicit H to match product format
                    test_product_h = test_mol.GetMol()
                    test_product = Chem.RemoveHs(test_product_h)
                    
                    # Compare canonical SMILES of the radicals
                    test_canonical = Chem.MolToSmiles(test_product)
                    
                    if test_canonical == product_canonical:
                        print(f"    Note: Matched to equivalent carbon at index {idx} via structure comparison")
                        return idx
    
    print(f"    Warning: Matched radical to parent atom {parent_radical_idx}, but not in indices_of_attack {indices_of_attack}")
    return None


def process_directory_with_mechgen(base_path, username, password, csv_filename='branching_ratios.csv'):
    """
    Process all directories, extract SMILES, get branching ratios from MechGen,
    and map them to heavy atom indices. Saves a CSV file in each directory.
    
    Args:
        base_path: Base directory to search for parent.pickle files
        username: MechGen username
        password: MechGen password
        csv_filename: Name of the CSV file to create in each directory
    """
    
    # Initialize MechGen client
    print("Logging into MechGen...")
    client = MechGenClient(username=username, password=password)
    
    total_directories_processed = 0
    total_pathways_found = 0
    
    for dir_path, _, filenames in os.walk(base_path):
        current_dir_name = os.path.basename(dir_path)
        
        # Check for radical electrons in parent molecule first
        has_radical = False
        for file in filenames:
            if fnmatch.fnmatch(file, 'parent.pickle'):
                filepath = os.path.join(dir_path, file)
                with open(filepath, 'rb') as f:
                    parent = pickle.load(f)
                
                parentMol = parent.molecule
                atoms = parentMol.GetAtoms()
                num_radical_electrons = 0
                for atom in atoms:
                    num_radical_electrons += atom.GetNumRadicalElectrons()
                    
                if num_radical_electrons > 0:
                    print(f"Skipping directory {current_dir_name} due to radical electrons")
                    has_radical = True
                    break
        
        # Skip the entire directory processing if radical electrons found
        if has_radical:
            continue
        
        # Process directory if no radicals
        for file in filenames:
            if fnmatch.fnmatch(file, 'parent.pickle'):
                filepath = os.path.join(dir_path, file)
                with open(filepath, 'rb') as f:
                    parent = pickle.load(f)
                
                parentMol = parent.molecule
                indices = parent.indicesOfAttack
                
                # Generate SMILES from parent molecule
                parent_smiles = generate_smiles_from_molecule(parentMol)
                print(f"\n{'='*70}")
                print(f"Processing: {current_dir_name}")
                print(f"Parent SMILES: {parent_smiles}")
                print(f"Indices of attack: {indices}")
                print(f"Number of non-equivalent carbons: {len(indices)}")
                print('='*70)
                
                # Store results for this directory
                directory_results = []
                
                # Submit to MechGen and get branching ratios
                try:
                    results = client.submit_smiles(parent_smiles, current_dir_name)
                    
                    if 'oh_reactions' in results and 'pathways' in results['oh_reactions']:
                        pathways = results['oh_reactions']['pathways']
                        
                        print(f"Found {len(pathways)} H abstraction pathways from MechGen")
                        
                        # Check if the number of pathways matches indices_of_attack
                        if len(pathways) != len(indices):
                            print(f"  WARNING: MechGen returned {len(pathways)} pathways but we have {len(indices)} non-equivalent carbons!")
                            print(f"  This may indicate a mismatch in structure interpretation.")
                        
                        for i, pathway in enumerate(pathways, 1):
                            product_smiles = pathway['product']
                            branching_ratio = pathway['branching_ratio']
                            
                            print(f"\n  Pathway {i}:")
                            print(f"    Product: {product_smiles}")
                            print(f"    Branching ratio: {branching_ratio}%")
                            
                            # Match product to parent carbon index
                            matched_index = match_product_to_parent_index(parentMol, product_smiles, indices)
                            
                            if matched_index is not None:
                                print(f"    ✓ Matched to parent carbon index: {matched_index}")
                            else:
                                print(f"    ✗ Could not match to parent carbon index")
                            
                            # Store result
                            result_row = {
                                'parent_smiles': parent_smiles,
                                'heavy_atom_index': matched_index,
                                'product_smiles': product_smiles,
                                'branching_ratio': branching_ratio
                            }
                            directory_results.append(result_row)
                        
                        # Save results to CSV in this directory
                        if directory_results:
                            df = pd.DataFrame(directory_results)
                            output_path = os.path.join(dir_path, csv_filename)
                            df.to_csv(output_path, index=False)
                            print(f"\n{'='*70}")
                            print(f"✓ Results saved to: {output_path}")
                            print(f"✓ Total pathways found: {len(directory_results)}")
                            print(f"✓ Successfully matched: {df['heavy_atom_index'].notna().sum()}/{len(directory_results)}")
                            print('='*70)
                            
                            total_directories_processed += 1
                            total_pathways_found += len(directory_results)
                    
                    else:
                        print(f"No OH reaction pathways found for {current_dir_name}")
                
                except Exception as e:
                    print(f"Error processing {current_dir_name}: {e}")
                    import traceback
                    traceback.print_exc()
    
    # Print overall summary
    print(f"\n{'='*70}")
    print(f"OVERALL SUMMARY")
    print(f"✓ Directories processed: {total_directories_processed}")
    print(f"✓ Total pathways found: {total_pathways_found}")
    print('='*70)


# Main execution
if __name__ == "__main__":
    base_path = '/Users/paras/Desktop/Atmospheric Project/Repository/Atmospheric-Reactions/scripts/MechGen_Access/'

    
    # MechGen credentials
    USERNAME = 'paraspb'
    PASSWORD = '#HeisenBoruah07'
    
    process_directory_with_mechgen(base_path, USERNAME, PASSWORD)
