import os
import pickle
from pathlib import Path
from rdkit import Chem
import fnmatch
from datetime import datetime

def update_parent_pickles_with_lower_ea(reference_pickle_paths, base_path, log_file_path=None):
    """
    Compare parent.pickle files with a reference list and update them if lower Ea values are found.
    Also replaces parents with missing or None Ea values.
    
    Parameters:
    - reference_pickle_paths: List of paths to reference pickle files
    - base_path: Base directory to search for parent.pickle files
    - log_file_path: Path to save the log file (optional)
    
    Returns:
    - Dictionary with update statistics
    """
    
    # Set up log file
    if log_file_path is None:
        timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")
        log_file_path = os.path.join(base_path, f"parent_update_log_{timestamp}.txt")
    
    def log_print(message):
        """Print to console and write to log file"""
        print(message)
        with open(log_file_path, 'a') as log_file:
            log_file.write(message + '\n')
    
    def check_missing_or_none_ea(obj):
        """Check if Ea attribute is missing or None"""
        if not hasattr(obj, 'Ea'):
            return True, "missing"
        elif getattr(obj, 'Ea') is None:
            return True, "is None"
        else:
            return False, "valid"
    
    def check_missing_attributes(obj, required_attributes):
        """Check which required attributes are missing from an object"""
        missing = []
        for attr in required_attributes:
            if not hasattr(obj, attr):
                missing.append(attr)
            elif getattr(obj, attr) is None:
                missing.append(f"{attr} (is None)")
        return missing
    
    # Initialize log file with header
    with open(log_file_path, 'w') as log_file:
        log_file.write(f"Parent Pickle Update Log\n")
        log_file.write(f"========================\n")
        log_file.write(f"Start time: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}\n")
        log_file.write(f"Base path: {base_path}\n")
        log_file.write(f"Reference files: {reference_pickle_paths}\n\n")
    
    # Load reference molecules from the provided pickle files
    reference_molecules = []
    log_print("Loading reference molecules...")
    
    for ref_path in reference_pickle_paths:
        if os.path.exists(ref_path):
            log_print(f"Loading from: {ref_path}")
            with open(ref_path, 'rb') as f:
                count = 0
                skipped_ref_count = 0
                while True:
                    try:
                        mol_obj = pickle.load(f)
                        
                        # Check reference molecules for missing attributes
                        missing_attrs = check_missing_attributes(mol_obj, ['molecule', 'Ea'])
                        if missing_attrs:
                            skipped_ref_count += 1
                            log_print(f"  Warning: Skipped reference molecule - missing: {', '.join(missing_attrs)}")
                        else:
                            reference_molecules.append(mol_obj)
                            count += 1
                    except EOFError:
                        break
            log_print(f"  Loaded {count} molecules from this file")
            if skipped_ref_count > 0:
                log_print(f"  Skipped {skipped_ref_count} reference molecules due to missing attributes")
        else:
            log_print(f"Warning: Reference file not found: {ref_path}")
    
    log_print(f"Loaded {len(reference_molecules)} total reference molecules")
    
    # Create a dictionary for quick lookup: SMILES -> molecule object with lowest Ea
    reference_dict = {}
    skipped_count = 0
    
    for mol_obj in reference_molecules:
        try:
            smiles = Chem.MolToSmiles(mol_obj.molecule, canonical=True)
            
            if smiles not in reference_dict:
                reference_dict[smiles] = mol_obj
            else:
                # Keep the one with lower Ea
                if mol_obj.Ea < reference_dict[smiles].Ea:
                    reference_dict[smiles] = mol_obj
        except Exception as e:
            log_print(f"Warning: Could not process reference molecule - {e}")
            skipped_count += 1
    
    log_print(f"Created reference dictionary with {len(reference_dict)} unique molecules")
    if skipped_count > 0:
        log_print(f"Skipped {skipped_count} molecules due to SMILES generation errors")
    
    # Statistics tracking
    stats = {
        'total_parent_files_found': 0,
        'total_parent_files_processed': 0,
        'matches_found': 0,
        'updates_made': 0,
        'no_update_needed': 0,
        'errors': 0,
        'missing_molecule': 0,
        'ea_missing_or_none_replaced': 0,
        'updated_files': [],
        'missing_molecule_details': [],
        'ea_issues_fixed': [],
        'log_file_path': log_file_path
    }
    
    # Search for parent.pickle files in the base path
    log_print(f"\nSearching for parent.pickle files in: {base_path}")
    log_print("-" * 80)
    
    for dirpath, dirnames, filenames in os.walk(base_path):
        if "parent.pickle" in filenames:
            parent_file_path = os.path.join(dirpath, "parent.pickle")
            stats['total_parent_files_found'] += 1
            
            try:
                # Load the parent pickle file
                with open(parent_file_path, 'rb') as f:
                    parent_obj = pickle.load(f)
                
                stats['total_parent_files_processed'] += 1
                
                # Check if molecule attribute is missing
                if not hasattr(parent_obj, 'molecule') or getattr(parent_obj, 'molecule') is None:
                    log_print(f"Skipping {parent_file_path}: Missing molecule attribute")
                    available_attrs = [attr for attr in dir(parent_obj) if not attr.startswith('_')]
                    log_print(f"  Available attributes: {', '.join(available_attrs[:10])}{'...' if len(available_attrs) > 10 else ''}")
                    
                    stats['missing_molecule'] += 1
                    stats['missing_molecule_details'].append({
                        'file_path': parent_file_path,
                        'available': available_attrs
                    })
                    continue
                
                # Get SMILES of parent molecule
                try:
                    parent_smiles = Chem.MolToSmiles(parent_obj.molecule, canonical=True)
                except Exception as e:
                    log_print(f"Error generating SMILES for {parent_file_path}: {e}")
                    stats['errors'] += 1
                    continue
                
                # Check if this SMILES exists in reference dictionary
                if parent_smiles in reference_dict:
                    stats['matches_found'] += 1
                    reference_obj = reference_dict[parent_smiles]
                    
                    log_print(f"\nFound match for: {parent_file_path}")
                    log_print(f"  SMILES: {parent_smiles}")
                    
                    # Check if parent has Ea issues
                    ea_has_issues, ea_status = check_missing_or_none_ea(parent_obj)
                    
                    if ea_has_issues:
                        log_print(f"  Parent Ea: {ea_status}")
                        log_print(f"  Reference Ea: {reference_obj.Ea:.6f}")
                        log_print(f"  ✓ Replacing parent (Ea {ea_status}) with reference molecule")
                        
                        # Create a backup of the original file
                        backup_path = parent_file_path + ".backup"
                        if os.path.exists(backup_path):
                            backup_path = parent_file_path + f".backup_{datetime.now().strftime('%H%M%S')}"
                        os.rename(parent_file_path, backup_path)
                        log_print(f"  Backup created: {backup_path}")
                        
                        # Save the updated parent object
                        with open(parent_file_path, 'wb') as f:
                            pickle.dump(reference_obj, f)
                        
                        stats['ea_missing_or_none_replaced'] += 1
                        stats['ea_issues_fixed'].append({
                            'file_path': parent_file_path,
                            'issue': ea_status,
                            'new_ea': reference_obj.Ea,
                            'backup_path': backup_path
                        })
                        
                    else:
                        # Both have valid Ea values, compare them
                        log_print(f"  Parent Ea: {parent_obj.Ea:.6f}")
                        log_print(f"  Reference Ea: {reference_obj.Ea:.6f}")
                        
                        if reference_obj.Ea < parent_obj.Ea:
                            # Update the parent with the reference object (lower Ea)
                            ea_diff = parent_obj.Ea - reference_obj.Ea
                            log_print(f"  ✓ Updating parent with lower Ea (difference: {ea_diff:.6f})")
                            
                            # Create a backup of the original file
                            backup_path = parent_file_path + ".backup"
                            if os.path.exists(backup_path):
                                backup_path = parent_file_path + f".backup_{datetime.now().strftime('%H%M%S')}"
                            os.rename(parent_file_path, backup_path)
                            log_print(f"  Backup created: {backup_path}")
                            
                            # Save the updated parent object
                            with open(parent_file_path, 'wb') as f:
                                pickle.dump(reference_obj, f)
                            
                            stats['updates_made'] += 1
                            stats['updated_files'].append({
                                'file_path': parent_file_path,
                                'old_ea': parent_obj.Ea,
                                'new_ea': reference_obj.Ea,
                                'improvement': ea_diff,
                                'backup_path': backup_path
                            })
                            
                        else:
                            ea_diff = reference_obj.Ea - parent_obj.Ea
                            log_print(f"  - No update needed (parent is better by {abs(ea_diff):.6f})")
                            stats['no_update_needed'] += 1
                else:
                    log_print(f"No match found for: {parent_file_path}")
                    log_print(f"  SMILES: {parent_smiles[:50]}...")
            
            except Exception as e:
                log_print(f"Error processing {parent_file_path}: {e}")
                stats['errors'] += 1
    
    # Print detailed summary
    log_print("\n" + "="*80)
    log_print("DETAILED UPDATE SUMMARY")
    log_print("="*80)
    log_print(f"Execution completed at: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}")
    log_print(f"Total parent.pickle files found: {stats['total_parent_files_found']}")
    log_print(f"Total parent.pickle files processed: {stats['total_parent_files_processed']}")
    log_print(f"Files with missing molecule attribute: {stats['missing_molecule']}")
    log_print(f"Matches found in reference: {stats['matches_found']}")
    log_print(f"Updates made (better Ea): {stats['updates_made']}")
    log_print(f"Ea missing/None replaced: {stats['ea_missing_or_none_replaced']}")
    log_print(f"No update needed: {stats['no_update_needed']}")
    log_print(f"Errors encountered: {stats['errors']}")
    
    # Detailed Ea issues fixed information
    if stats['ea_issues_fixed']:
        log_print(f"\nEa ISSUES FIXED:")
        log_print("-" * 80)
        for detail in stats['ea_issues_fixed']:
            log_print(f"File: {detail['file_path']}")
            log_print(f"  Issue: Ea {detail['issue']}")
            log_print(f"  New Ea: {detail['new_ea']:.6f}")
            log_print(f"  Backup: {detail['backup_path']}")
            log_print("")
    
    # Detailed missing molecule information
    if stats['missing_molecule_details']:
        log_print(f"\nMISSING MOLECULE ATTRIBUTE:")
        log_print("-" * 80)
        for detail in stats['missing_molecule_details']:
            log_print(f"File: {detail['file_path']}")
            log_print(f"  Available: {', '.join(detail['available'][:10])}{'...' if len(detail['available']) > 10 else ''}")
            log_print("")
    
    if stats['updated_files']:
        log_print(f"\nDETAILED BETTER Ea UPDATES:")
        log_print("-" * 80)
        total_improvement = 0
        for update_info in stats['updated_files']:
            log_print(f"File: {update_info['file_path']}")
            log_print(f"  Old Ea: {update_info['old_ea']:.6f}")
            log_print(f"  New Ea: {update_info['new_ea']:.6f}")
            log_print(f"  Improvement: {update_info['improvement']:.6f}")
            log_print(f"  Backup: {update_info['backup_path']}")
            log_print("")
            total_improvement += update_info['improvement']
        
        if stats['updated_files']:
            log_print(f"Total Ea improvement: {total_improvement:.6f}")
            log_print(f"Average Ea improvement per update: {total_improvement/len(stats['updated_files']):.6f}")
    
    total_replacements = stats['updates_made'] + stats['ea_missing_or_none_replaced']
    log_print(f"\nTOTAL REPLACEMENTS MADE: {total_replacements}")
    
    log_print(f"\nLog file saved to: {log_file_path}")
    
    return stats

# Example usage
if __name__ == "__main__":
    # Define paths to reference pickle files
    reference_pickle_paths = [
        '/home/paraspb/Atmospheric/Alkane_Oxidation_Process/Automated_Data/isoPentane/Iteration-2/Products/UniqueProducts.pickle',
        # '/home/paraspb/Atmospheric/Atmospheric-Reactions/codes/main/Pentane-test/Iteration-2/UniqueProducts.pickle',
        # '/home/paraspb/Atmospheric/Atmospheric-Reactions/codes/main/Pentane-test/Iteration-3/UniqueProducts.pickle'
        # Add more reference pickle file paths as needed
    ]
    
    # Define base path to search for parent.pickle files
    base_path = '/home/paraspb/Atmospheric/Alkane_Oxidation_Process/Automated_Data/isoPentane/Iteration-3'
    
    # Optional: specify custom log file path
    custom_log_path = os.path.join(base_path, "parent_replacement_log.txt")
    
    # Run the update process
    results = update_parent_pickles_with_lower_ea(reference_pickle_paths, base_path, custom_log_path)
    
    print(f"\nProcess completed. Check log file: {results['log_file_path']}")