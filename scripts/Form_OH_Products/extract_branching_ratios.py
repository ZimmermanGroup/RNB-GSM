"""
Extract branching ratios for H abstraction from SAPRC MechGen.

This script:
1. Logs into MechGen
2. Submits VOC SMILES strings
3. Gets OH reaction data
4. Extracts branching ratios for each H abstraction site
5. Saves results to CSV
"""

import os
from mechGen import MechGenClient
import pandas as pd
import time

def extract_branching_ratios(smiles_list, username, password):
    """
    Extract branching ratios for a list of SMILES strings.
    
    Args:
        smiles_list: List of tuples (smiles, compound_name)
        username: MechGen username
        password: MechGen password
    
    Returns:
        DataFrame with branching ratios for each compound
    """
    
    # Login to MechGen
    client = MechGenClient(username=username, password=password)
    
    all_data = []
    
    for smiles, name in smiles_list:
        print(f"\n{'='*70}")
        print(f"Processing: {name} ({smiles})")
        print('='*70)
        
        # Submit SMILES and get results
        results = client.submit_smiles(smiles, name)
        
        # Extract branching ratio data
        if 'oh_reactions' in results and 'pathways' in results['oh_reactions']:
            pathways = results['oh_reactions']['pathways']
            
            print(f"\n✓ Found {len(pathways)} H abstraction pathways:")
            
            for i, pathway in enumerate(pathways, 1):
                reactant = pathway['reactant']
                product = pathway['product']
                branching = pathway['branching_ratio']
                
                print(f"  {i}. {reactant} → {product}")
                print(f"     Branching ratio: {branching}%")
                
                # Store data - simplified output with just SMILES and branching ratio
                data_row = {
                    'reactant_smiles': smiles,
                    'product_smiles': product,
                    'branching_ratio': branching,
                }
                all_data.append(data_row)
        else:
            print("⚠ No OH reaction pathways found")
            # Don't record anything if no pathways found
        
        # Be nice to the server
        time.sleep(1)
    
    # Convert to DataFrame
    df = pd.DataFrame(all_data)
    return df


def main():
    """
    Main execution function.
    """
    
    print("="*70)
    print("SAPRC MECHGEN - BRANCHING RATIO EXTRACTION")
    print("="*70)
    
    # Credentials are read from environment variables so they are never
    # committed to the repository. Set them before running:
    #   export MECHGEN_USER='your_username'
    #   export MECHGEN_PASS='your_password'
    USERNAME = os.environ['MECHGEN_USER']
    PASSWORD = os.environ['MECHGEN_PASS']
    
    # Define your VOCs here
    # Format: (SMILES, compound_name)
    voc_list = [
        ('CCO', 'Ethanol'),
        ('CC(C)O', 'Isopropanol'),
        ('CCCC', 'Butane'),
        ('CC(C)C', 'Isobutane'),
        ('CCCCC', 'Pentane'),
        ('CC(C)CC', 'Isopentane'),
        # Add more of your VOC SMILES strings here:
        # ('SMILES_STRING', 'Compound Name'),
    ]
    
    print(f"\nProcessing {len(voc_list)} compounds...")
    
    # Extract branching ratios
    results_df = extract_branching_ratios(voc_list, USERNAME, PASSWORD)
    
    # Save to CSV
    output_file = 'branching_ratios.csv'
    results_df.to_csv(output_file, index=False)
    
    print("\n" + "="*70)
    print("RESULTS SUMMARY")
    print("="*70)
    print(f"\n✓ Processed {len(voc_list)} compounds")
    print(f"✓ Found {len(results_df)} total pathways")
    print(f"✓ Results saved to: {output_file}")
    
    # Display summary
    print("\n" + "="*70)
    print("BRANCHING RATIOS BY COMPOUND")
    print("="*70)
    
    for compound in voc_list:
        smiles_str = compound[0]
        name = compound[1]
        compound_data = results_df[results_df['reactant_smiles'] == smiles_str]
        
        if len(compound_data) > 0:
            print(f"\n{name} ({smiles_str}):")
            for _, row in compound_data.iterrows():
                print(f"  {row['product_smiles']}: {row['branching_ratio']}%")
        else:
            print(f"\n{name} ({smiles_str}): No pathways found")
    
    print("\n" + "="*70)
    
    return results_df


if __name__ == "__main__":
    df = main()
    
    # Optional: Display the full DataFrame
    print("\nFull DataFrame:")
    print(df.to_string())
