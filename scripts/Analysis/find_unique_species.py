#!/usr/bin/env python3
"""
Script to identify unique species across different reaction networks.

This script compares reaction networks to find:
1. Species unique to each radical type (Cl vs OH)
2. Species unique to each precursor (n-pentane vs iso-pentane)
3. Species common across all networks
4. Species only reachable through specific radical-precursor combinations

USAGE:
    1. Edit the CONFIGURATION section below
    2. Run: python find_unique_species.py
"""

import networkx as nx
from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.offsetbox import OffsetImage, AnnotationBbox
from rdkit import Chem
from rdkit.Chem import Draw, AllChem
import numpy as np

# ============================================================================
# CONFIGURATION - EDIT THESE PATHS
# ============================================================================

# Define your graph files
# Format: {identifier: path_to_graphml_file}
GRAPH_FILES = {
    'n-Pentane_Cl': "/Users/paras/Desktop/Atmospheric Project/Repository/Analysis/CCSD(t)/Cl-graph/Results/n-Pentane_extracted_1/reaction_network_n-Pentane_extracted.graphml",
    'iso-Pentane_Cl': '/Users/paras/Desktop/Atmospheric Project/Repository/Analysis/CCSD(t)/Cl-graph/Results/isopentane_extracted_1/reaction_network_isopentane_extracted.graphml',
    'n-Pentane_OH': '/Users/paras/Desktop/Atmospheric Project/Repository/Analysis/CCSD(t)/OH-graph/Results/n-Pentane_extracted_1/reaction_network_n-Pentane_extracted.graphml',
    'iso-Pentane_OH': '/Users/paras/Desktop/Atmospheric Project/Repository/Analysis/CCSD(t)/OH-graph/Results/isopentane_extracted_1/reaction_network_isopentane_extracted.graphml',
}

# Output directory
OUTPUT_DIR = '/Users/paras/Desktop/Atmospheric Project/Repository/Analysis/CCSD(t)/Unique-Species-Analysis/'

# Number of molecules to display in visualizations
TOP_N_DISPLAY = 10

# ============================================================================
# END CONFIGURATION
# ============================================================================


def is_radical(smiles):
    """
    Check if a molecule is a radical species.
    
    Radicals have unpaired electrons and are indicated in SMILES by:
    - Bracketed atoms with missing H (e.g., [CH2] instead of [CH3])
    - Explicit radicals (rare in SMILES, but possible)
    
    We'll use RDKit to check for unpaired electrons.
    """
    if not smiles or smiles == 'Unknown':
        return False
    
    try:
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            return False
        
        # Check each atom for unpaired electrons (radicals)
        for atom in mol.GetAtoms():
            # GetNumRadicalElectrons() returns the number of unpaired electrons
            if atom.GetNumRadicalElectrons() > 0:
                return True
        
        return False
    except:
        # If there's any error in parsing, assume it's not a radical
        return False


def load_graphs(graph_files):
    """Load all graph files and extract node information."""
    graphs = {}
    
    print(f"\n{'='*80}")
    print("LOADING REACTION NETWORKS")
    print('='*80)
    
    for name, path in graph_files.items():
        graph_path = Path(path)
        if not graph_path.exists():
            print(f"❌ Error: File not found: {path}")
            continue
        
        # Load graph
        G = nx.read_graphml(str(graph_path))
        graphs[name] = G
        
        print(f"\n{name}:")
        print(f"  Nodes: {len(G.nodes)}")
        print(f"  Edges: {len(G.edges)}")
    
    return graphs


def extract_species_info(graphs):
    """Extract species information from graphs, tracking both radicals and non-radicals."""
    species_data = {}
    radical_data = {}
    species_stats = {}
    
    for graph_name, G in graphs.items():
        species_set = {}
        radical_set = {}
        
        for node in G.nodes():
            formula = G.nodes[node].get('molFormula', 'Unknown')
            
            # Check if this is a radical species
            if is_radical(node):
                radical_set[node] = formula
            else:
                species_set[node] = formula
        
        species_data[graph_name] = species_set
        radical_data[graph_name] = radical_set
        
        # Store statistics
        species_stats[graph_name] = {
            'total_nodes': len(G.nodes()),
            'non_radical_count': len(species_set),
            'radical_count': len(radical_set)
        }
        
        print(f"  Non-radicals: {len(species_set)}, Radicals: {len(radical_set)}, Total: {len(G.nodes())}")
    
    return species_data, radical_data, species_stats


def analyze_unique_species(species_data, radical_data, species_stats):
    """Analyze unique and common species across graphs, including radical/non-radical breakdown."""
    
    print(f"\n{'='*80}")
    print("ANALYZING UNIQUE SPECIES (NON-RADICALS)")
    print('='*80)
    
    # Get all graph names and species sets
    graph_names = list(species_data.keys())
    species_sets = {name: set(data.keys()) for name, data in species_data.items()}
    radical_sets = {name: set(data.keys()) for name, data in radical_data.items()}
    
    # Separate by precursor and radical
    npentane_cl = species_sets.get('n-Pentane_Cl', set())
    isopentane_cl = species_sets.get('iso-Pentane_Cl', set())
    npentane_oh = species_sets.get('n-Pentane_OH', set())
    isopentane_oh = species_sets.get('iso-Pentane_OH', set())
    
    # Analysis results
    results = {
        'all_species': {},
        'by_precursor': {},
        'by_radical': {},
        'by_combination': {},
        'common_all': set(),
    }
    
    # 1. Species unique to each graph
    print("\n--- Species Unique to Each Network (Non-Radicals) ---")
    for name in graph_names:
        other_graphs = [species_sets[other] for other in graph_names if other != name]
        all_other_species = set().union(*other_graphs) if other_graphs else set()
        unique_to_this = species_sets[name] - all_other_species
        
        results['all_species'][name] = {
            'total': len(species_sets[name]),
            'unique': unique_to_this,
            'unique_count': len(unique_to_this),
            'radical_count': len(radical_sets[name]),
            'total_nodes': species_stats[name]['total_nodes']
        }
        
        print(f"\n{name}:")
        print(f"  Total nodes: {species_stats[name]['total_nodes']}")
        print(f"  Non-radical species: {len(species_sets[name])}")
        print(f"  Radical species: {len(radical_sets[name])}")
        print(f"  Unique non-radicals: {len(unique_to_this)}")
        print(f"  Unique to this network: {len(unique_to_this)}")
    
    # 2. Species by precursor (regardless of radical)
    print("\n--- Species by Precursor ---")
    
    # n-Pentane species (both Cl and OH)
    npentane_all = npentane_cl | npentane_oh
    npentane_only = npentane_all - (isopentane_cl | isopentane_oh)
    
    results['by_precursor']['n-Pentane'] = {
        'total': npentane_all,
        'unique': npentane_only,
        'total_count': len(npentane_all),
        'unique_count': len(npentane_only)
    }
    
    print(f"\nn-Pentane (Cl + OH combined):")
    print(f"  Total species: {len(npentane_all)}")
    print(f"  Unique to n-Pentane: {len(npentane_only)}")
    
    # iso-Pentane species (both Cl and OH)
    isopentane_all = isopentane_cl | isopentane_oh
    isopentane_only = isopentane_all - (npentane_cl | npentane_oh)
    
    results['by_precursor']['iso-Pentane'] = {
        'total': isopentane_all,
        'unique': isopentane_only,
        'total_count': len(isopentane_all),
        'unique_count': len(isopentane_only)
    }
    
    print(f"\niso-Pentane (Cl + OH combined):")
    print(f"  Total species: {len(isopentane_all)}")
    print(f"  Unique to iso-Pentane: {len(isopentane_only)}")
    
    # 3. Species by radical (regardless of precursor)
    print("\n--- Species by Radical Type ---")
    
    # Cl-initiated species (both precursors)
    cl_all = npentane_cl | isopentane_cl
    cl_only = cl_all - (npentane_oh | isopentane_oh)
    
    results['by_radical']['Cl'] = {
        'total': cl_all,
        'unique': cl_only,
        'total_count': len(cl_all),
        'unique_count': len(cl_only)
    }
    
    print(f"\nCl-radical (both precursors):")
    print(f"  Total species: {len(cl_all)}")
    print(f"  Unique to Cl-radical: {len(cl_only)}")
    
    # OH-initiated species (both precursors)
    oh_all = npentane_oh | isopentane_oh
    oh_only = oh_all - (npentane_cl | isopentane_cl)
    
    results['by_radical']['OH'] = {
        'total': oh_all,
        'unique': oh_only,
        'total_count': len(oh_all),
        'unique_count': len(oh_only)
    }
    
    print(f"\nOH-radical (both precursors):")
    print(f"  Total species: {len(oh_all)}")
    print(f"  Unique to OH-radical: {len(oh_only)}")
    
    # 4. Species by specific combination
    print("\n--- Species by Specific Precursor-Radical Combination ---")
    
    # n-Pentane + Cl only
    npentane_cl_only = npentane_cl - (isopentane_cl | npentane_oh | isopentane_oh)
    results['by_combination']['n-Pentane_Cl_only'] = npentane_cl_only
    print(f"\nOnly in n-Pentane + Cl: {len(npentane_cl_only)} species")
    
    # n-Pentane + OH only
    npentane_oh_only = npentane_oh - (isopentane_cl | npentane_cl | isopentane_oh)
    results['by_combination']['n-Pentane_OH_only'] = npentane_oh_only
    print(f"Only in n-Pentane + OH: {len(npentane_oh_only)} species")

    
    
    # iso-Pentane + Cl only
    isopentane_cl_only = isopentane_cl - (npentane_cl | npentane_oh | isopentane_oh)
    results['by_combination']['iso-Pentane_Cl_only'] = isopentane_cl_only
    print(f"Only in iso-Pentane + Cl: {len(isopentane_cl_only)} species")
    
    # iso-Pentane + OH only
    isopentane_oh_only = isopentane_oh - (npentane_cl | npentane_oh | isopentane_cl)
    results['by_combination']['iso-Pentane_OH_only'] = isopentane_oh_only
    print(f"Only in iso-Pentane + OH: {len(isopentane_oh_only)} species")
    
    # 5. Common species across all networks
    common_all = npentane_cl & isopentane_cl & npentane_oh & isopentane_oh
    results['common_all'] = common_all
    
    print(f"\n--- Common Species ---")
    print(f"Present in ALL 4 networks: {len(common_all)} species")
    
    # 6. OH-specific analysis (comparing just the two OH networks)
    print("\n--- OH-Radical Specific Comparison ---")
    
    # Species unique to n-Pentane OH (within OH networks only)
    npentane_oh_unique_in_oh = npentane_oh - isopentane_oh
    results['oh_comparison'] = {
        'n-Pentane_OH_unique': npentane_oh_unique_in_oh,
        'n-Pentane_OH_unique_count': len(npentane_oh_unique_in_oh),
    }
    print(f"n-Pentane OH unique (vs iso-Pentane OH): {len(npentane_oh_unique_in_oh)} species")
    
    # Species unique to iso-Pentane OH (within OH networks only)
    isopentane_oh_unique_in_oh = isopentane_oh - npentane_oh
    results['oh_comparison']['iso-Pentane_OH_unique'] = isopentane_oh_unique_in_oh
    results['oh_comparison']['iso-Pentane_OH_unique_count'] = len(isopentane_oh_unique_in_oh)
    print(f"iso-Pentane OH unique (vs n-Pentane OH): {len(isopentane_oh_unique_in_oh)} species")
    
    # Species common to both OH networks
    common_oh = npentane_oh & isopentane_oh
    results['oh_comparison']['common_OH'] = common_oh
    results['oh_comparison']['common_OH_count'] = len(common_oh)
    print(f"Common to both OH networks: {len(common_oh)} species")
    
    # 7. Cl-specific analysis (comparing just the two Cl networks)
    print("\n--- Cl-Radical Specific Comparison ---")
    
    # Species unique to n-Pentane Cl (within Cl networks only)
    npentane_cl_unique_in_cl = npentane_cl - isopentane_cl
    results['cl_comparison'] = {
        'n-Pentane_Cl_unique': npentane_cl_unique_in_cl,
        'n-Pentane_Cl_unique_count': len(npentane_cl_unique_in_cl),
    }
    print(f"n-Pentane Cl unique (vs iso-Pentane Cl): {len(npentane_cl_unique_in_cl)} species")
    
    # Species unique to iso-Pentane Cl (within Cl networks only)
    isopentane_cl_unique_in_cl = isopentane_cl - npentane_cl
    results['cl_comparison']['iso-Pentane_Cl_unique'] = isopentane_cl_unique_in_cl
    results['cl_comparison']['iso-Pentane_Cl_unique_count'] = len(isopentane_cl_unique_in_cl)
    print(f"iso-Pentane Cl unique (vs n-Pentane Cl): {len(isopentane_cl_unique_in_cl)} species")
    
    # Species common to both Cl networks
    common_cl = npentane_cl & isopentane_cl
    results['cl_comparison']['common_Cl'] = common_cl
    results['cl_comparison']['common_Cl_count'] = len(common_cl)
    print(f"Common to both Cl networks: {len(common_cl)} species")
    
    # 8. Cl-initiated unique species by root (Cl vs OH for each precursor)
    print("\n--- Cl-Initiated Unique Species by Root ---")
    
    # n-Pentane: Species in Cl but not in OH
    npentane_cl_vs_oh = npentane_cl - npentane_oh
    results['cl_by_root'] = {
        'n-Pentane_Cl_unique_vs_OH': npentane_cl_vs_oh,
        'n-Pentane_Cl_unique_vs_OH_count': len(npentane_cl_vs_oh),
    }
    print(f"n-Pentane Cl unique (vs n-Pentane OH): {len(npentane_cl_vs_oh)} species")
    
    # iso-Pentane: Species in Cl but not in OH
    isopentane_cl_vs_oh = isopentane_cl - isopentane_oh
    results['cl_by_root']['iso-Pentane_Cl_unique_vs_OH'] = isopentane_cl_vs_oh
    results['cl_by_root']['iso-Pentane_Cl_unique_vs_OH_count'] = len(isopentane_cl_vs_oh)
    print(f"iso-Pentane Cl unique (vs iso-Pentane OH): {len(isopentane_cl_vs_oh)} species")
    
    return results



def save_results_to_csv(results, species_data, output_dir):
    """Save analysis results to CSV files."""
    
    output_path = Path(output_dir)
    output_path.mkdir(parents=True, exist_ok=True)
    
    print(f"\n{'='*80}")
    print("SAVING RESULTS TO CSV")
    print('='*80)
    
    # Helper function to get formula from SMILES
    def get_formulas(smiles_set, all_species_data):
        formulas = []
        for smile in smiles_set:
            for graph_data in all_species_data.values():
                if smile in graph_data:
                    formulas.append((smile, graph_data[smile]))
                    break
        return formulas
    
    # 1. Save unique species for each network
    for graph_name, data in results['all_species'].items():
        if data['unique']:
            unique_list = get_formulas(data['unique'], species_data)
            df = pd.DataFrame(unique_list, columns=['SMILES', 'Formula'])
            csv_file = output_path / f"unique_{graph_name.replace('-', '_').replace(' ', '_')}.csv"
            df.to_csv(csv_file, index=False)
            print(f"✅ Saved: {csv_file.name} ({len(unique_list)} species)")
    
    # 2. Save species by precursor
    for precursor, data in results['by_precursor'].items():
        if data['unique']:
            unique_list = get_formulas(data['unique'], species_data)
            df = pd.DataFrame(unique_list, columns=['SMILES', 'Formula'])
            csv_file = output_path / f"unique_to_{precursor.replace('-', '')}_only.csv"
            df.to_csv(csv_file, index=False)
            print(f"✅ Saved: {csv_file.name} ({len(unique_list)} species)")
    
    # 3. Save species by radical
    for radical, data in results['by_radical'].items():
        if data['unique']:
            unique_list = get_formulas(data['unique'], species_data)
            df = pd.DataFrame(unique_list, columns=['SMILES', 'Formula'])
            csv_file = output_path / f"unique_to_{radical}_radical_only.csv"
            df.to_csv(csv_file, index=False)
            print(f"✅ Saved: {csv_file.name} ({len(unique_list)} species)")
    
    # 4. Save species by combination
    for combo_name, smiles_set in results['by_combination'].items():
        if smiles_set:
            unique_list = get_formulas(smiles_set, species_data)
            df = pd.DataFrame(unique_list, columns=['SMILES', 'Formula'])
            csv_file = output_path / f"unique_{combo_name}.csv"
            df.to_csv(csv_file, index=False)
            print(f"✅ Saved: {csv_file.name} ({len(unique_list)} species)")
    
    # 5. Save common species
    if results['common_all']:
        common_list = get_formulas(results['common_all'], species_data)
        df = pd.DataFrame(common_list, columns=['SMILES', 'Formula'])
        csv_file = output_path / "common_to_all_networks.csv"
        df.to_csv(csv_file, index=False)
        print(f"✅ Saved: {csv_file.name} ({len(common_list)} species)")
    
    # 6. Save OH-specific comparison
    if 'oh_comparison' in results:
        oh_comp = results['oh_comparison']
        
        # n-Pentane OH unique
        if oh_comp['n-Pentane_OH_unique']:
            unique_list = get_formulas(oh_comp['n-Pentane_OH_unique'], species_data)
            df = pd.DataFrame(unique_list, columns=['SMILES', 'Formula'])
            csv_file = output_path / "OH_comparison_nPentane_unique.csv"
            df.to_csv(csv_file, index=False)
            print(f"✅ Saved: {csv_file.name} ({len(unique_list)} species)")
        
        # iso-Pentane OH unique
        if oh_comp['iso-Pentane_OH_unique']:
            unique_list = get_formulas(oh_comp['iso-Pentane_OH_unique'], species_data)
            df = pd.DataFrame(unique_list, columns=['SMILES', 'Formula'])
            csv_file = output_path / "OH_comparison_isoPentane_unique.csv"
            df.to_csv(csv_file, index=False)
            print(f"✅ Saved: {csv_file.name} ({len(unique_list)} species)")
        
        # Common to both OH
        if oh_comp['common_OH']:
            common_list = get_formulas(oh_comp['common_OH'], species_data)
            df = pd.DataFrame(common_list, columns=['SMILES', 'Formula'])
            csv_file = output_path / "OH_comparison_common.csv"
            df.to_csv(csv_file, index=False)
            print(f"✅ Saved: {csv_file.name} ({len(common_list)} species)")
    
    # 7. Save Cl-specific comparison
    if 'cl_comparison' in results:
        cl_comp = results['cl_comparison']
        
        # n-Pentane Cl unique
        if cl_comp['n-Pentane_Cl_unique']:
            unique_list = get_formulas(cl_comp['n-Pentane_Cl_unique'], species_data)
            df = pd.DataFrame(unique_list, columns=['SMILES', 'Formula'])
            csv_file = output_path / "Cl_comparison_nPentane_unique.csv"
            df.to_csv(csv_file, index=False)
            print(f"✅ Saved: {csv_file.name} ({len(unique_list)} species)")
        
        # iso-Pentane Cl unique
        if cl_comp['iso-Pentane_Cl_unique']:
            unique_list = get_formulas(cl_comp['iso-Pentane_Cl_unique'], species_data)
            df = pd.DataFrame(unique_list, columns=['SMILES', 'Formula'])
            csv_file = output_path / "Cl_comparison_isoPentane_unique.csv"
            df.to_csv(csv_file, index=False)
            print(f"✅ Saved: {csv_file.name} ({len(unique_list)} species)")
        
        # Common to both Cl
        if cl_comp['common_Cl']:
            common_list = get_formulas(cl_comp['common_Cl'], species_data)
            df = pd.DataFrame(common_list, columns=['SMILES', 'Formula'])
            csv_file = output_path / "Cl_comparison_common.csv"
            df.to_csv(csv_file, index=False)
            print(f"✅ Saved: {csv_file.name} ({len(common_list)} species)")
    
    # 8. Save Cl-initiated unique species by root (Cl vs OH for each precursor)
    if 'cl_by_root' in results:
        cl_root = results['cl_by_root']
        
        # n-Pentane Cl unique vs OH
        if cl_root['n-Pentane_Cl_unique_vs_OH']:
            unique_list = get_formulas(cl_root['n-Pentane_Cl_unique_vs_OH'], species_data)
            df = pd.DataFrame(unique_list, columns=['SMILES', 'Formula'])
            csv_file = output_path / "Cl_unique_nPentane_vs_OH.csv"
            df.to_csv(csv_file, index=False)
            print(f"✅ Saved: {csv_file.name} ({len(unique_list)} species - n-Pentane Cl unique vs n-Pentane OH)")
        
        # iso-Pentane Cl unique vs OH
        if cl_root['iso-Pentane_Cl_unique_vs_OH']:
            unique_list = get_formulas(cl_root['iso-Pentane_Cl_unique_vs_OH'], species_data)
            df = pd.DataFrame(unique_list, columns=['SMILES', 'Formula'])
            csv_file = output_path / "Cl_unique_isoPentane_vs_OH.csv"
            df.to_csv(csv_file, index=False)
            print(f"✅ Saved: {csv_file.name} ({len(unique_list)} species - iso-Pentane Cl unique vs iso-Pentane OH)")
    
    # 9. Create summary CSV
    summary_data = {
        'Category': [],
        'Count': [],
        'Description': []
    }
    
    # Add individual networks with radical/non-radical breakdown
    for name, data in results['all_species'].items():
        summary_data['Category'].append(f"{name} (Total Nodes)")
        summary_data['Count'].append(data['total_nodes'])
        summary_data['Description'].append(f"All nodes in {name}")
        
        summary_data['Category'].append(f"{name} (Non-Radicals)")
        summary_data['Count'].append(data['total'])
        summary_data['Description'].append(f"Non-radical species in {name}")
        
        summary_data['Category'].append(f"{name} (Radicals)")
        summary_data['Count'].append(data['radical_count'])
        summary_data['Description'].append(f"Radical species in {name}")
        
        summary_data['Category'].append(f"{name} (Unique Non-Radicals)")
        summary_data['Count'].append(data['unique_count'])
        summary_data['Description'].append(f"Non-radical species only in {name}")
    
    # Add by precursor
    for precursor, data in results['by_precursor'].items():
        summary_data['Category'].append(f"{precursor} (All)")
        summary_data['Count'].append(data['total_count'])
        summary_data['Description'].append(f"All species from {precursor} (Cl + OH)")
        
        summary_data['Category'].append(f"{precursor} (Unique)")
        summary_data['Count'].append(data['unique_count'])
        summary_data['Description'].append(f"Species unique to {precursor}")
    
    # Add by radical
    for radical, data in results['by_radical'].items():
        summary_data['Category'].append(f"{radical}-radical (All)")
        summary_data['Count'].append(data['total_count'])
        summary_data['Description'].append(f"All species from {radical} (both precursors)")
        
        summary_data['Category'].append(f"{radical}-radical (Unique)")
        summary_data['Count'].append(data['unique_count'])
        summary_data['Description'].append(f"Species unique to {radical}-radical")
    
    # Add combinations
    for combo_name, smiles_set in results['by_combination'].items():
        summary_data['Category'].append(combo_name.replace('_', ' '))
        summary_data['Count'].append(len(smiles_set))
        summary_data['Description'].append(f"Species only in this combination")
    
    # Add common
    summary_data['Category'].append("Common to ALL")
    summary_data['Count'].append(len(results['common_all']))
    summary_data['Description'].append("Species in all 4 networks")
    
    # Add OH comparison
    if 'oh_comparison' in results:
        oh_comp = results['oh_comparison']
        summary_data['Category'].append("OH: n-Pentane unique")
        summary_data['Count'].append(oh_comp['n-Pentane_OH_unique_count'])
        summary_data['Description'].append("Species only in n-Pentane OH (vs iso-Pentane OH)")
        
        summary_data['Category'].append("OH: iso-Pentane unique")
        summary_data['Count'].append(oh_comp['iso-Pentane_OH_unique_count'])
        summary_data['Description'].append("Species only in iso-Pentane OH (vs n-Pentane OH)")
        
        summary_data['Category'].append("OH: Common")
        summary_data['Count'].append(oh_comp['common_OH_count'])
        summary_data['Description'].append("Species common to both OH networks")
    
    # Add Cl comparison
    if 'cl_comparison' in results:
        cl_comp = results['cl_comparison']
        summary_data['Category'].append("Cl: n-Pentane unique")
        summary_data['Count'].append(cl_comp['n-Pentane_Cl_unique_count'])
        summary_data['Description'].append("Species only in n-Pentane Cl (vs iso-Pentane Cl)")
        
        summary_data['Category'].append("Cl: iso-Pentane unique")
        summary_data['Count'].append(cl_comp['iso-Pentane_Cl_unique_count'])
        summary_data['Description'].append("Species only in iso-Pentane Cl (vs n-Pentane Cl)")
        
        summary_data['Category'].append("Cl: Common")
        summary_data['Count'].append(cl_comp['common_Cl_count'])
        summary_data['Description'].append("Species common to both Cl networks")
    
    # Add Cl by root (Cl vs OH for each precursor)
    if 'cl_by_root' in results:
        cl_root = results['cl_by_root']
        summary_data['Category'].append("Cl unique: n-Pentane (vs OH)")
        summary_data['Count'].append(cl_root['n-Pentane_Cl_unique_vs_OH_count'])
        summary_data['Description'].append("Species in n-Pentane Cl but NOT in n-Pentane OH")
        
        summary_data['Category'].append("Cl unique: iso-Pentane (vs OH)")
        summary_data['Count'].append(cl_root['iso-Pentane_Cl_unique_vs_OH_count'])
        summary_data['Description'].append("Species in iso-Pentane Cl but NOT in iso-Pentane OH")
    
    df_summary = pd.DataFrame(summary_data)
    summary_file = output_path / "summary_unique_species.csv"
    df_summary.to_csv(summary_file, index=False)
    print(f"\n✅ Saved summary: {summary_file.name}")


def visualize_unique_species(results, species_data, output_dir, top_n=10):
    """Create visualizations of unique species with molecular structures."""
    
    output_path = Path(output_dir)
    output_path.mkdir(parents=True, exist_ok=True)
    
    print(f"\n{'='*80}")
    print("CREATING VISUALIZATIONS")
    print('='*80)
    
    def create_molecule_visualization(smiles_list, formulas, title, filename):
        """Create a grid visualization of molecules."""
        
        if not smiles_list:
            print(f"  ⚠️  No molecules to visualize for {filename}")
            return
        
        # Limit to top_n
        n_display = min(len(smiles_list), top_n)
        smiles_display = smiles_list[:n_display]
        formulas_display = formulas[:n_display]
        
        # Calculate grid dimensions
        n_cols = min(3, n_display)
        n_rows = (n_display + n_cols - 1) // n_cols
        
        fig, axes = plt.subplots(n_rows, n_cols, figsize=(5*n_cols, 5*n_rows))
        if n_rows == 1 and n_cols == 1:
            axes = np.array([[axes]])
        elif n_rows == 1 or n_cols == 1:
            axes = axes.reshape(n_rows, n_cols)
        
        fig.suptitle(title, fontsize=18, fontweight='bold', y=0.98)
        
        for idx, (smile, formula) in enumerate(zip(smiles_display, formulas_display)):
            row = idx // n_cols
            col = idx % n_cols
            ax = axes[row, col]
            ax.axis('off')
            
            try:
                mol = Chem.MolFromSmiles(smile)
                if mol is not None:
                    AllChem.Compute2DCoords(mol)
                    img = Draw.MolToImage(mol, size=(400, 400), kekulize=True, wedgeBonds=True)
                    ax.imshow(img)
                    ax.set_title(f"{formula}\n{smile[:40]}{'...' if len(smile) > 40 else ''}", 
                               fontsize=25, fontweight='bold')
                else:
                    ax.text(0.5, 0.5, f"{formula}\nCannot parse SMILES", 
                           ha='center', va='center', fontsize=25)
            except Exception as e:
                ax.text(0.5, 0.5, f"{formula}\nError: {str(e)[:30]}", 
                       ha='center', va='center', fontsize=25)
        
        # Hide unused subplots
        for idx in range(n_display, n_rows * n_cols):
            row = idx // n_cols
            col = idx % n_cols
            axes[row, col].axis('off')
        
        plt.tight_layout()
        output_file = output_path / filename
        plt.savefig(output_file, dpi=300, bbox_inches='tight')
        plt.close()
        
        print(f"  ✅ Saved: {filename} ({n_display} molecules)")
    
    # Helper to get formulas
    def get_formulas_list(smiles_set):
        formulas = []
        smiles_ordered = []
        for smile in smiles_set:
            for graph_data in species_data.values():
                if smile in graph_data:
                    formulas.append(graph_data[smile])
                    smiles_ordered.append(smile)
                    break
        return smiles_ordered, formulas
    
    # Function to create visualization showing ALL molecules
    def create_molecule_visualization_all(smiles_list, formulas, title, filename, species_data, output_path):
        """Create a grid visualization of ALL molecules (not limited to top_n)."""
        
        if not smiles_list:
            print(f"  ⚠️  No molecules to visualize for {filename}")
            return
        
        n_display = len(smiles_list)  # Show ALL molecules
        smiles_display = smiles_list
        formulas_display = formulas
        
        # Calculate grid dimensions
        n_cols = min(6, n_display)  # Use 6 columns for better layout
        n_rows = (n_display + n_cols - 1) // n_cols
        
        fig, axes = plt.subplots(n_rows, n_cols, figsize=(5*n_cols, 5*n_rows))
        
        # Handle different subplot array shapes
        if n_display == 1:
            axes = np.array([[axes]])
        elif n_rows == 1 or n_cols == 1:
            axes = axes.reshape(n_rows, n_cols)
        
        # fig.suptitle(title, fontsize=18, fontweight='bold', y=0.98)
        
        for idx, (smile, formula) in enumerate(zip(smiles_display, formulas_display)):
            row = idx // n_cols
            col = idx % n_cols
            ax = axes[row, col]
            ax.axis('off')
            
            try:
                mol = Chem.MolFromSmiles(smile)
                if mol is not None:
                    AllChem.Compute2DCoords(mol)
                    img = Draw.MolToImage(mol, size=(400, 400), kekulize=True, wedgeBonds=True)
                    ax.imshow(img)
                    ax.set_title(f"{formula}\n{smile[:40]}{'...' if len(smile) > 40 else ''}", 
                               fontsize=25, fontweight='bold')
                else:
                    ax.text(0.5, 0.5, f"{formula}\nCannot parse SMILES", 
                           ha='center', va='center', fontsize=25)
            except Exception as e:
                ax.text(0.5, 0.5, f"{formula}\nError: {str(e)[:30]}", 
                       ha='center', va='center', fontsize=25)
        
        # Hide unused subplots
        for idx in range(n_display, n_rows * n_cols):
            row = idx // n_cols
            col = idx % n_cols
            axes[row, col].axis('off')
        
        plt.tight_layout()
        output_file = output_path / filename
        plt.savefig(output_file, dpi=300, bbox_inches='tight')
        plt.close()
        
        print(f"  ✅ Saved: {filename} (ALL {n_display} molecules)")

    
    # Visualize species by combination
    for combo_name, smiles_set in results['by_combination'].items():
        if smiles_set:
            smiles_list, formulas = get_formulas_list(smiles_set)
            title = f"Unique Species: {combo_name.replace('_', ' ')}\n({len(smiles_set)} total, showing top {min(top_n, len(smiles_set))})"
            filename = f"visualization_{combo_name}.png"
            create_molecule_visualization(smiles_list, formulas, title, filename)
    
    # Visualize common species
    if results['common_all']:
        smiles_list, formulas = get_formulas_list(results['common_all'])
        formulas = [f.split('_')[0] for f in formulas]  # Extract formula part before any additional info
        smiles_list=[Chem.CanonSmiles(s) for s in smiles_list]  # Canonicalize SMILES
        title = f"Common Species Across All Networks\n({len(results['common_all'])} total, showing top {min(top_n, len(smiles_list))})"
        create_molecule_visualization_all(smiles_list, formulas, title, "visualization_common_all.png", species_data, output_path)
    
    # Visualize OH comparison
    if 'oh_comparison' in results:
        oh_comp = results['oh_comparison']
        
        # n-Pentane OH unique
        if oh_comp['n-Pentane_OH_unique']:
            smiles_list, formulas = get_formulas_list(oh_comp['n-Pentane_OH_unique'])
            formulas = [f.split('_')[0] for f in formulas]  # Extract formula part before any additional info
            smiles_list=[Chem.CanonSmiles(s) for s in smiles_list]  # Canonicalize SMILES
            title = f"OH Networks: n-Pentane Unique Species\n({len(oh_comp['n-Pentane_OH_unique'])} total, showing top {min(top_n, len(smiles_list))})"
            create_molecule_visualization(smiles_list, formulas, title, "visualization_OH_nPentane_unique.png")
        
        # iso-Pentane OH unique
        if oh_comp['iso-Pentane_OH_unique']:
            smiles_list, formulas = get_formulas_list(oh_comp['iso-Pentane_OH_unique'])
            smiles_list=[Chem.CanonSmiles(s) for s in smiles_list]  # Canonicalize SMILES
            title = f"OH Networks: iso-Pentane Unique Species\n({len(oh_comp['iso-Pentane_OH_unique'])} total, showing top {min(top_n, len(smiles_list))})"
            create_molecule_visualization(smiles_list, formulas, title, "visualization_OH_isoPentane_unique.png")
        
        # Common OH
        if oh_comp['common_OH']:
            smiles_list, formulas = get_formulas_list(oh_comp['common_OH'])
            smiles_list=[Chem.CanonSmiles(s) for s in smiles_list]  # Canonicalize SMILES
            title = f"OH Networks: Common Species\n({len(oh_comp['common_OH'])} total, showing top {min(top_n, len(smiles_list))})"
            create_molecule_visualization_all(smiles_list, formulas, title, "visualization_OH_common.png", species_data, output_path)
    
    # Visualize Cl comparison
    if 'cl_comparison' in results:
        cl_comp = results['cl_comparison']
        
        # n-Pentane Cl unique
        if cl_comp['n-Pentane_Cl_unique']:
            smiles_list, formulas = get_formulas_list(cl_comp['n-Pentane_Cl_unique'])
            smiles_list=[Chem.CanonSmiles(s) for s in smiles_list]  # Canonicalize SMILES
            title = f"Cl Networks: n-Pentane Unique Species\n({len(cl_comp['n-Pentane_Cl_unique'])} total, showing top {min(top_n, len(smiles_list))})"
            create_molecule_visualization(smiles_list, formulas, title, "visualization_Cl_nPentane_unique.png")
        
        # iso-Pentane Cl unique
        if cl_comp['iso-Pentane_Cl_unique']:
            smiles_list, formulas = get_formulas_list(cl_comp['iso-Pentane_Cl_unique'])
            smiles_list=[Chem.CanonSmiles(s) for s in smiles_list]  # Canonicalize SMILES
            title = f"Cl Networks: iso-Pentane Unique Species\n({len(cl_comp['iso-Pentane_Cl_unique'])} total, showing top {min(top_n, len(smiles_list))})"
            create_molecule_visualization(smiles_list, formulas, title, "visualization_Cl_isoPentane_unique.png")
        
        # Common Cl
        if cl_comp['common_Cl']:
            smiles_list, formulas = get_formulas_list(cl_comp['common_Cl'])
            formulas = [f.split('_')[0] for f in formulas]  # Extract formula part before any additional info
            smiles_list=[Chem.CanonSmiles(s) for s in smiles_list]  # Canonicalize SMILES
            title = f"Cl Networks: Common Species\n({len(cl_comp['common_Cl'])} total, showing top {min(top_n, len(smiles_list))})"
            create_molecule_visualization_all(smiles_list, formulas, title, "visualization_Cl_common.png",species_data, output_path)
    
    # Visualize Cl-unique by root (Cl vs OH for each precursor)
    if 'cl_by_root' in results:
        cl_root = results['cl_by_root']
        
        # n-Pentane Cl unique vs OH - SHOW ALL
        if cl_root['n-Pentane_Cl_unique_vs_OH']:
            smiles_list, formulas = get_formulas_list(cl_root['n-Pentane_Cl_unique_vs_OH'])
            formulas = [f.split('_')[0] for f in formulas]  # Extract formula part before any additional info
            total_count = len(smiles_list)
            title = f"n-Pentane: Cl-Unique Species (vs OH)\n(All {total_count} species)"
            # Create visualization showing ALL molecules (not limited to top_n)
            smiles_list=[Chem.CanonSmiles(s) for s in smiles_list]  # Canonicalize SMILES
            create_molecule_visualization_all(smiles_list, formulas, title, "visualization_Cl_unique_nPentane_vs_OH.png", species_data, output_path)
        
        # iso-Pentane Cl unique vs OH - SHOW ALL
        if cl_root['iso-Pentane_Cl_unique_vs_OH']:
            smiles_list, formulas = get_formulas_list(cl_root['iso-Pentane_Cl_unique_vs_OH'])
            formulas = [f.split('_')[0] for f in formulas]  # Extract formula part before any additional info
            total_count = len(smiles_list)
            title = f"iso-Pentane: Cl-Unique Species (vs OH)\n(All {total_count} species)"
            # Create visualization showing ALL molecules (not limited to top_n)
            smiles_list=[Chem.CanonSmiles(s) for s in smiles_list]  # Canonicalize SMILES
            create_molecule_visualization_all(smiles_list, formulas, title, "visualization_Cl_unique_isoPentane_vs_OH.png", species_data, output_path)


def create_venn_summary(results, output_dir):
    """Create a summary visualization showing overlaps and radical/non-radical breakdown."""
    
    output_path = Path(output_dir)
    
    fig, ax = plt.subplots(figsize=(14, 12))
    ax.axis('off')
    
    # Title
    fig.suptitle("Unique Species Analysis Summary", fontsize=20, fontweight='bold')
    
    # Create summary boxes
    y_pos = 0.95
    spacing = 0.15
    
    # Add radical/non-radical breakdown at the top
    ax.text(0.5, y_pos, "Network Statistics: Radical vs Non-Radical Species", 
           ha='center', fontsize=16, fontweight='bold', transform=ax.transAxes,
           bbox=dict(boxstyle='round,pad=0.5', facecolor='lightblue', alpha=0.3))
    y_pos -= 0.06
    
    for name, data in results['all_species'].items():
        total = data['total_nodes']
        non_rad = data['total']
        rad = data['radical_count']
        non_rad_pct = (non_rad / total * 100) if total > 0 else 0
        rad_pct = (rad / total * 100) if total > 0 else 0
        
        ax.text(0.15, y_pos, f"{name}:", fontsize=11, fontweight='bold', transform=ax.transAxes)
        ax.text(0.45, y_pos, f"Total: {total}", fontsize=11, transform=ax.transAxes)
        ax.text(0.60, y_pos, f"Non-Radicals: {non_rad} ({non_rad_pct:.1f}%)", 
               fontsize=11, color='green', transform=ax.transAxes)
        ax.text(0.80, y_pos, f"Radicals: {rad} ({rad_pct:.1f}%)", 
               fontsize=11, color='red', transform=ax.transAxes)
        y_pos -= 0.04
    
    y_pos -= 0.08
    
    # By combination
    ax.text(0.5, y_pos, "Species by Precursor-Radical Combination", 
           ha='center', fontsize=16, fontweight='bold', transform=ax.transAxes)
    y_pos -= 0.08
    
    for combo_name, smiles_set in results['by_combination'].items():
        display_name = combo_name.replace('_', ' ')
        count = len(smiles_set)
        ax.text(0.2, y_pos, f"{display_name}:", fontsize=12, fontweight='bold', transform=ax.transAxes)
        ax.text(0.7, y_pos, f"{count} unique species", fontsize=12, transform=ax.transAxes)
        y_pos -= 0.05
    
    y_pos -= 0.05
    
    # By precursor
    ax.text(0.5, y_pos, "Species by Precursor (Both Radicals)", 
           ha='center', fontsize=16, fontweight='bold', transform=ax.transAxes)
    y_pos -= 0.08
    
    for precursor, data in results['by_precursor'].items():
        ax.text(0.2, y_pos, f"{precursor} unique:", fontsize=12, fontweight='bold', transform=ax.transAxes)
        ax.text(0.7, y_pos, f"{data['unique_count']} species", fontsize=12, transform=ax.transAxes)
        y_pos -= 0.05
    
    y_pos -= 0.05
    
    # By radical
    ax.text(0.5, y_pos, "Species by Radical Type (Both Precursors)", 
           ha='center', fontsize=16, fontweight='bold', transform=ax.transAxes)
    y_pos -= 0.08
    
    for radical, data in results['by_radical'].items():
        ax.text(0.2, y_pos, f"{radical}-radical unique:", fontsize=12, fontweight='bold', transform=ax.transAxes)
        ax.text(0.7, y_pos, f"{data['unique_count']} species", fontsize=12, transform=ax.transAxes)
        y_pos -= 0.05
    
    y_pos -= 0.05
    
    # Common
    ax.text(0.5, y_pos, "Common Species", 
           ha='center', fontsize=16, fontweight='bold', transform=ax.transAxes)
    y_pos -= 0.08
    ax.text(0.2, y_pos, "In ALL 4 networks:", fontsize=12, fontweight='bold', transform=ax.transAxes)
    ax.text(0.7, y_pos, f"{len(results['common_all'])} species", fontsize=12, transform=ax.transAxes)
    
    output_file = output_path / "summary_visualization.png"
    plt.tight_layout()
    plt.savefig(output_file, dpi=300, bbox_inches='tight')
    plt.close()
    
    print(f"  ✅ Saved: summary_visualization.png")


def identify_functional_groups(smiles):
    """
    Identify key functional groups in a molecule.
    
    Args:
        smiles: SMILES string of the molecule
        
    Returns:
        dict: Dictionary with counts of each functional group
    """
    try:
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            return None
        
        functional_groups = {
            'carbonyl': 0,      # C=O (aldehydes, ketones)
            'hydroxyl': 0,      # O-H (alcohols)
            'carboxylic': 0,    # -COOH (carboxylic acids)
        }
        
        # SMARTS patterns for functional groups
        # Carbonyl: C=O not in carboxylic acid
        carbonyl_pattern = Chem.MolFromSmarts('[CX3](=O)[!O]')  # Aldehyde/ketone, not acid
        carbonyl_pattern2 = Chem.MolFromSmarts('[CX3H1](=O)')   # Aldehyde specifically
        
        # Hydroxyl: O-H (alcohol, not in carboxylic acid)
        hydroxyl_pattern = Chem.MolFromSmarts('[OX2H][C]')
        
        # Carboxylic acid: -COOH
        carboxylic_pattern = Chem.MolFromSmarts('[CX3](=O)[OX2H1]')
        
        # Count matches
        if carbonyl_pattern:
            functional_groups['carbonyl'] += len(mol.GetSubstructMatches(carbonyl_pattern))
        if carbonyl_pattern2:
            functional_groups['carbonyl'] += len(mol.GetSubstructMatches(carbonyl_pattern2))
        
        if hydroxyl_pattern:
            functional_groups['hydroxyl'] = len(mol.GetSubstructMatches(hydroxyl_pattern))
        
        if carboxylic_pattern:
            carboxylic_matches = len(mol.GetSubstructMatches(carboxylic_pattern))
            functional_groups['carboxylic'] = carboxylic_matches
            # Subtract carboxylic matches from hydroxyl (COOH contains both C=O and OH)
            functional_groups['hydroxyl'] = max(0, functional_groups['hydroxyl'] - carboxylic_matches)
            functional_groups['carbonyl'] = max(0, functional_groups['carbonyl'] - carboxylic_matches)
        
        return functional_groups
    
    except Exception as e:
        print(f"    Error analyzing {smiles}: {e}")
        return None


def analyze_functional_groups_by_network(species_data, graphs, output_path):
    """
    Analyze functional groups for non-radical species in each network.
    Groups by precursor and radical type. Includes pathway statistics.
    
    Args:
        species_data: Dictionary of {graph_name: {smiles: formula}}
        graphs: Dictionary of {graph_name: NetworkX graph object}
        output_path: Path to save results
    """
    print(f"\n{'='*80}")
    print("FUNCTIONAL GROUP ANALYSIS (Non-Radical Species)")
    print('='*80)
    
    # Create dedicated folder for functional group analysis
    output_path = Path(output_path) / "Functional-Group-Analysis"
    output_path.mkdir(parents=True, exist_ok=True)
    print(f"\n📁 Output folder: {output_path}")
    
    # Results storage
    fg_results = {}
    detailed_results = []
    pathway_stats = []  # New: Store pathway statistics per functional group
    
    for graph_name, species in species_data.items():
        print(f"\n{graph_name}:")
        print(f"  Analyzing {len(species)} non-radical species...")
        
        # Get the graph for pathway calculations
        G = graphs[graph_name]
        
        # Parse graph name to get precursor and radical
        if 'n-Pentane_Cl' in graph_name:
            precursor, radical = 'n-Pentane', 'Cl'
        elif 'iso-Pentane_Cl' in graph_name:
            precursor, radical = 'iso-Pentane', 'Cl'
        elif 'n-Pentane_OH' in graph_name:
            precursor, radical = 'n-Pentane', 'OH'
        elif 'iso-Pentane_OH' in graph_name:
            precursor, radical = 'iso-Pentane', 'OH'
        else:
            precursor, radical = 'Unknown', 'Unknown'
        
        # Count functional groups and pathways
        fg_counts = {
            'carbonyl': 0,
            'hydroxyl': 0,
            'carboxylic': 0,
            'molecules_with_carbonyl': 0,
            'molecules_with_hydroxyl': 0,
            'molecules_with_carboxylic': 0,
            'total_molecules': len(species),
            'carbonyl_pathways': 0,
            'hydroxyl_pathways': 0,
            'carboxylic_pathways': 0
        }
        
        for smiles, formula in species.items():
            # Get pathway count for this molecule
            pathways = G.in_degree(smiles) if smiles in G else 0
            
            fg = identify_functional_groups(smiles)
            if fg:
                fg_counts['carbonyl'] += fg['carbonyl']
                fg_counts['hydroxyl'] += fg['hydroxyl']
                fg_counts['carboxylic'] += fg['carboxylic']
                
                # Track molecules and pathways by functional group
                if fg['carbonyl'] > 0:
                    fg_counts['molecules_with_carbonyl'] += 1
                    fg_counts['carbonyl_pathways'] += pathways
                if fg['hydroxyl'] > 0:
                    fg_counts['molecules_with_hydroxyl'] += 1
                    fg_counts['hydroxyl_pathways'] += pathways
                if fg['carboxylic'] > 0:
                    fg_counts['molecules_with_carboxylic'] += 1
                    fg_counts['carboxylic_pathways'] += pathways
                
                # Store detailed info
                if any(fg.values()):  # If has any functional group
                    detailed_results.append({
                        'Precursor': precursor,
                        'Radical': radical,
                        'Network': graph_name,
                        'SMILES': smiles,
                        'Formula': formula,
                        'Formation_Pathways': pathways,
                        'Carbonyl_Count': fg['carbonyl'],
                        'Hydroxyl_Count': fg['hydroxyl'],
                        'Carboxylic_Count': fg['carboxylic'],
                        'Has_Carbonyl': 'Yes' if fg['carbonyl'] > 0 else 'No',
                        'Has_Hydroxyl': 'Yes' if fg['hydroxyl'] > 0 else 'No',
                        'Has_Carboxylic': 'Yes' if fg['carboxylic'] > 0 else 'No'
                    })
        
        fg_results[graph_name] = {
            'precursor': precursor,
            'radical': radical,
            **fg_counts
        }
        
        # Calculate average pathways per molecule for each functional group
        avg_carbonyl_pathways = fg_counts['carbonyl_pathways'] / fg_counts['molecules_with_carbonyl'] if fg_counts['molecules_with_carbonyl'] > 0 else 0
        avg_hydroxyl_pathways = fg_counts['hydroxyl_pathways'] / fg_counts['molecules_with_hydroxyl'] if fg_counts['molecules_with_hydroxyl'] > 0 else 0
        avg_carboxylic_pathways = fg_counts['carboxylic_pathways'] / fg_counts['molecules_with_carboxylic'] if fg_counts['molecules_with_carboxylic'] > 0 else 0
        
        # Store pathway statistics
        pathway_stats.append({
            'Precursor': precursor,
            'Radical': radical,
            'Network': graph_name,
            'Functional_Group': 'Carbonyl',
            'Molecule_Count': fg_counts['molecules_with_carbonyl'],
            'Total_Pathways': fg_counts['carbonyl_pathways'],
            'Avg_Pathways_per_Molecule': avg_carbonyl_pathways
        })
        pathway_stats.append({
            'Precursor': precursor,
            'Radical': radical,
            'Network': graph_name,
            'Functional_Group': 'Hydroxyl',
            'Molecule_Count': fg_counts['molecules_with_hydroxyl'],
            'Total_Pathways': fg_counts['hydroxyl_pathways'],
            'Avg_Pathways_per_Molecule': avg_hydroxyl_pathways
        })
        pathway_stats.append({
            'Precursor': precursor,
            'Radical': radical,
            'Network': graph_name,
            'Functional_Group': 'Carboxylic',
            'Molecule_Count': fg_counts['molecules_with_carboxylic'],
            'Total_Pathways': fg_counts['carboxylic_pathways'],
            'Avg_Pathways_per_Molecule': avg_carboxylic_pathways
        })
        
        # Print summary
        print(f"    Carbonyl groups: {fg_counts['carbonyl']} total, in {fg_counts['molecules_with_carbonyl']} molecules, {fg_counts['carbonyl_pathways']} pathways (avg: {avg_carbonyl_pathways:.2f})")
        print(f"    Hydroxyl groups: {fg_counts['hydroxyl']} total, in {fg_counts['molecules_with_hydroxyl']} molecules, {fg_counts['hydroxyl_pathways']} pathways (avg: {avg_hydroxyl_pathways:.2f})")
        print(f"    Carboxylic groups: {fg_counts['carboxylic']} total, in {fg_counts['molecules_with_carboxylic']} molecules, {fg_counts['carboxylic_pathways']} pathways (avg: {avg_carboxylic_pathways:.2f})")
    
    # Create summary DataFrame
    summary_data = []
    for graph_name, data in fg_results.items():
        summary_data.append({
            'Precursor': data['precursor'],
            'Radical': data['radical'],
            'Network': graph_name,
            'Total_Non_Radical_Species': data['total_molecules'],
            'Total_Carbonyl_Groups': data['carbonyl'],
            'Molecules_With_Carbonyl': data['molecules_with_carbonyl'],
            'Percent_With_Carbonyl': f"{100*data['molecules_with_carbonyl']/data['total_molecules']:.1f}%" if data['total_molecules'] > 0 else '0%',
            'Carbonyl_Total_Pathways': data['carbonyl_pathways'],
            'Carbonyl_Avg_Pathways': f"{data['carbonyl_pathways']/data['molecules_with_carbonyl']:.2f}" if data['molecules_with_carbonyl'] > 0 else '0.00',
            'Total_Hydroxyl_Groups': data['hydroxyl'],
            'Molecules_With_Hydroxyl': data['molecules_with_hydroxyl'],
            'Percent_With_Hydroxyl': f"{100*data['molecules_with_hydroxyl']/data['total_molecules']:.1f}%" if data['total_molecules'] > 0 else '0%',
            'Hydroxyl_Total_Pathways': data['hydroxyl_pathways'],
            'Hydroxyl_Avg_Pathways': f"{data['hydroxyl_pathways']/data['molecules_with_hydroxyl']:.2f}" if data['molecules_with_hydroxyl'] > 0 else '0.00',
            'Total_Carboxylic_Groups': data['carboxylic'],
            'Molecules_With_Carboxylic': data['molecules_with_carboxylic'],
            'Percent_With_Carboxylic': f"{100*data['molecules_with_carboxylic']/data['total_molecules']:.1f}%" if data['total_molecules'] > 0 else '0%',
            'Carboxylic_Total_Pathways': data['carboxylic_pathways'],
            'Carboxylic_Avg_Pathways': f"{data['carboxylic_pathways']/data['molecules_with_carboxylic']:.2f}" if data['molecules_with_carboxylic'] > 0 else '0.00'
        })
    
    summary_df = pd.DataFrame(summary_data)
    detailed_df = pd.DataFrame(detailed_results)
    pathway_df = pd.DataFrame(pathway_stats)
    
    # Save to CSV files in dedicated folder
    summary_file = output_path / "functional_group_summary.csv"
    summary_df.to_csv(summary_file, index=False)
    print(f"\n  ✅ Saved summary: {summary_file}")
    
    detailed_file = output_path / "functional_group_detailed.csv"
    detailed_df.to_csv(detailed_file, index=False)
    print(f"  ✅ Saved detailed results: {detailed_file}")
    
    pathway_file = output_path / "functional_group_pathway_statistics.csv"
    pathway_df.to_csv(pathway_file, index=False)
    print(f"  ✅ Saved pathway statistics: {pathway_file}")
    
    # Create visualization
    create_functional_group_visualization(summary_df, pathway_df, output_path)
    
    return fg_results


def create_functional_group_visualization(summary_df, pathway_df, output_path):
    """
    Create bar chart visualizations for functional group analysis, including pathway statistics.
    """
    print(f"\n  Creating functional group visualizations...")
    
    # Prepare data for plotting
    networks = summary_df['Network'].tolist()
    labels = [f"{row['Precursor']}\n{row['Radical']}" for _, row in summary_df.iterrows()]
    
    # Convert percentage strings to floats
    carbonyl_pct = [float(p.rstrip('%')) for p in summary_df['Percent_With_Carbonyl']]
    hydroxyl_pct = [float(p.rstrip('%')) for p in summary_df['Percent_With_Hydroxyl']]
    carboxylic_pct = [float(p.rstrip('%')) for p in summary_df['Percent_With_Carboxylic']]
    
    # Extract pathway data
    carbonyl_avg_pathways = [float(p) for p in summary_df['Carbonyl_Avg_Pathways']]
    hydroxyl_avg_pathways = [float(p) for p in summary_df['Hydroxyl_Avg_Pathways']]
    carboxylic_avg_pathways = [float(p) for p in summary_df['Carboxylic_Avg_Pathways']]
    
    # Create figure with subplots (3x2 grid)
    fig, axes = plt.subplots(3, 2, figsize=(16, 18))
    fig.suptitle('Functional Group Analysis of Non-Radical Species (with Pathway Statistics)', fontsize=16, fontweight='bold')
    
    # Color scheme
    colors = ['#2196F3', '#4CAF50', '#FF9800', '#9C27B0']
    
    # Plot 1: Percentage of molecules with each functional group
    ax = axes[0, 0]
    x = np.arange(len(labels))
    width = 0.25
    
    ax.bar(x - width, carbonyl_pct, width, label='Carbonyl (C=O)', color='#FF6B6B')
    ax.bar(x, hydroxyl_pct, width, label='Hydroxyl (OH)', color='#4ECDC4')
    ax.bar(x + width, carboxylic_pct, width, label='Carboxylic (COOH)', color='#95E1D3')
    
    ax.set_ylabel('Percentage of Molecules (%)', fontsize=12)
    ax.set_title('% of Molecules Containing Each Functional Group', fontsize=13, fontweight='bold')
    ax.set_xticks(x)
    ax.set_xticklabels(labels, fontsize=10)
    ax.legend()
    ax.grid(axis='y', alpha=0.3)
    
    # Plot 2: Total number of functional groups
    ax = axes[0, 1]
    carbonyl_total = summary_df['Total_Carbonyl_Groups'].tolist()
    hydroxyl_total = summary_df['Total_Hydroxyl_Groups'].tolist()
    carboxylic_total = summary_df['Total_Carboxylic_Groups'].tolist()
    
    ax.bar(x - width, carbonyl_total, width, label='Carbonyl', color='#FF6B6B')
    ax.bar(x, hydroxyl_total, width, label='Hydroxyl', color='#4ECDC4')
    ax.bar(x + width, carboxylic_total, width, label='Carboxylic', color='#95E1D3')
    
    ax.set_ylabel('Total Count', fontsize=12)
    ax.set_title('Total Number of Functional Groups', fontsize=13, fontweight='bold')
    ax.set_xticks(x)
    ax.set_xticklabels(labels, fontsize=10)
    ax.legend()
    ax.grid(axis='y', alpha=0.3)
    
    # Plot 3: Number of molecules with functional groups
    ax = axes[1, 0]
    carbonyl_mols = summary_df['Molecules_With_Carbonyl'].tolist()
    hydroxyl_mols = summary_df['Molecules_With_Hydroxyl'].tolist()
    carboxylic_mols = summary_df['Molecules_With_Carboxylic'].tolist()
    
    ax.bar(x - width, carbonyl_mols, width, label='Carbonyl', color='#FF6B6B')
    ax.bar(x, hydroxyl_mols, width, label='Hydroxyl', color='#4ECDC4')
    ax.bar(x + width, carboxylic_mols, width, label='Carboxylic', color='#95E1D3')
    
    ax.set_ylabel('Number of Molecules', fontsize=12)
    ax.set_title('Number of Molecules with Functional Groups', fontsize=13, fontweight='bold')
    ax.set_xticks(x)
    ax.set_xticklabels(labels, fontsize=10)
    ax.legend()
    ax.grid(axis='y', alpha=0.3)
    
    # Plot 4: Average pathways per molecule for each functional group
    ax = axes[1, 1]
    
    ax.bar(x - width, carbonyl_avg_pathways, width, label='Carbonyl', color='#FF6B6B')
    ax.bar(x, hydroxyl_avg_pathways, width, label='Hydroxyl', color='#4ECDC4')
    ax.bar(x + width, carboxylic_avg_pathways, width, label='Carboxylic', color='#95E1D3')
    
    ax.set_ylabel('Avg Pathways per Molecule', fontsize=12)
    ax.set_title('Average Formation Pathways per Molecule (by Functional Group)', fontsize=13, fontweight='bold')
    ax.set_xticks(x)
    ax.set_xticklabels(labels, fontsize=10)
    ax.legend()
    ax.grid(axis='y', alpha=0.3)
    
    # Plot 5: Total pathways by functional group
    ax = axes[2, 0]
    carbonyl_total_pathways = summary_df['Carbonyl_Total_Pathways'].tolist()
    hydroxyl_total_pathways = summary_df['Hydroxyl_Total_Pathways'].tolist()
    carboxylic_total_pathways = summary_df['Carboxylic_Total_Pathways'].tolist()
    
    ax.bar(x - width, carbonyl_total_pathways, width, label='Carbonyl', color='#FF6B6B')
    ax.bar(x, hydroxyl_total_pathways, width, label='Hydroxyl', color='#4ECDC4')
    ax.bar(x + width, carboxylic_total_pathways, width, label='Carboxylic', color='#95E1D3')
    
    ax.set_ylabel('Total Pathways', fontsize=12)
    ax.set_title('Total Formation Pathways (by Functional Group)', fontsize=13, fontweight='bold')
    ax.set_xticks(x)
    ax.set_xticklabels(labels, fontsize=10)
    ax.legend()
    ax.grid(axis='y', alpha=0.3)
    
    # Plot 6: Comparison table with pathway stats
    ax = axes[2, 1]
    ax.axis('off')
    
    # Create table data
    table_data = []
    table_data.append(['Network', 'Total\nSpecies', 'Carbonyl\n%', 'C=O\nAvg Path', 'Hydroxyl\n%', 'OH\nAvg Path', 'Carboxylic\n%', 'COOH\nAvg Path'])
    for _, row in summary_df.iterrows():
        table_data.append([
            f"{row['Precursor']}/{row['Radical']}",
            str(row['Total_Non_Radical_Species']),
            row['Percent_With_Carbonyl'],
            row['Carbonyl_Avg_Pathways'],
            row['Percent_With_Hydroxyl'],
            row['Hydroxyl_Avg_Pathways'],
            row['Percent_With_Carboxylic'],
            row['Carboxylic_Avg_Pathways']
        ])
    
    table = ax.table(cellText=table_data, cellLoc='center', loc='center',
                     colWidths=[0.15, 0.1, 0.12, 0.12, 0.12, 0.12, 0.12, 0.12])
    table.auto_set_font_size(False)
    table.set_fontsize(8)
    table.scale(1, 2.5)
    
    # Style header row
    for i in range(8):
        table[(0, i)].set_facecolor('#E3F2FD')
        table[(0, i)].set_text_props(weight='bold', fontsize=7)
    
    # Alternate row colors
    for i in range(1, len(table_data)):
        for j in range(8):
            if i % 2 == 0:
                table[(i, j)].set_facecolor('#F5F5F5')
    
    ax.set_title('Summary Statistics with Pathway Data', fontsize=13, fontweight='bold', pad=20)
    
    # Save figure
    output_file = output_path / "functional_group_analysis.png"
    plt.tight_layout()
    plt.savefig(output_file, dpi=300, bbox_inches='tight')
    plt.close()
    
    print(f"  ✅ Saved visualization: {output_file}")


if __name__ == "__main__":
    print(f"\n{'='*80}")
    print("UNIQUE SPECIES ANALYSIS")
    print("Finding species unique to each precursor-radical combination")
    print('='*80)
    
    # Load graphs
    graphs = load_graphs(GRAPH_FILES)
    
    if len(graphs) < 4:
        print(f"\n❌ Error: Need 4 graphs for analysis. Found {len(graphs)}.")
        print("Please check the file paths in the CONFIGURATION section.")
        exit(1)
    
    # Extract species information (both radicals and non-radicals)
    species_data, radical_data, species_stats = extract_species_info(graphs)
    
    # Analyze unique species
    results = analyze_unique_species(species_data, radical_data, species_stats)
    
    # Save results to CSV
    save_results_to_csv(results, species_data, OUTPUT_DIR)
    
    # Create visualizations
    visualize_unique_species(results, species_data, OUTPUT_DIR, top_n=TOP_N_DISPLAY)
    
    # Create summary visualization
    create_venn_summary(results, OUTPUT_DIR)
    
    # Analyze functional groups
    print(f"\n{'='*80}")
    print("FUNCTIONAL GROUP ANALYSIS")
    print('='*80)
    analyze_functional_groups_by_network(species_data, graphs, OUTPUT_DIR)
    
    print(f"\n{'='*80}")
    print("✅ ANALYSIS COMPLETE!")
    print(f"📁 All results saved to: {OUTPUT_DIR}")
    print('='*80)
    print("\nFiles created:")
    print("  - unique_*.csv - Species unique to each network/combination")
    print("  - common_to_all_networks.csv - Species in all 4 networks")
    print("  - summary_unique_species.csv - Summary of all counts")
    print("  - visualization_*.png - Molecular structures of unique species")
    print("  - summary_visualization.png - Overview of all categories")
    print("  - Functional-Group-Analysis/ - Folder with functional group statistics")
    print("      * functional_group_summary.csv - Network-level statistics with pathway data")
    print("      * functional_group_detailed.csv - Molecule-level data with pathways")
    print("      * functional_group_pathway_statistics.csv - Pathway stats by functional group")
    print("      * functional_group_analysis.png - 6-panel visualization")
    print('='*80)
