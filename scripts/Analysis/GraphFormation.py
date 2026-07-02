import networkx as nx
import pickle
import os
import pandas as pd
from rdkit import Chem
from pathlib import Path
from typing import List, Dict, Any, Set, Tuple
from collections import defaultdict
from datetime import datetime
import sys
from math import inf
from rdkit.Chem import Draw, rdDepictor, rdMolDescriptors
from PIL import Image
from io import BytesIO
from GraphAnalysis import save_laplacian_matrix, save_centrality_visualizations, analyze_cross_metric_centrality
from Graph_analysis_Viz import (create_degree_centrality_connections_bar_graph, create_combined_degree_centrality_comparison,
                                 create_in_degree_bar_graph, create_out_degree_bar_graph,
                                 create_in_degree_comparison, create_out_degree_comparison,
                                 create_betweenness_centrality_bar_graph, create_combined_betweenness_centrality_comparison)
from ExportGraphasPickle import export_graph_to_iteration_pickles,test_exported_pickle_files


def load_molecules_from_pickle(pickle_path: str, ea_cutoff: float = None, mass_cutoff: float = None, verbose: bool = False) -> List[Any]:
    """
    Load molecule objects from a pickle file with optional filtering.
    Handles both single molecule and list of molecules stored in pickle file.
    
    Args:
        pickle_path (str): Path to the pickle file
        ea_cutoff (float, optional): Maximum Ea value to include (molecules with Ea <= cutoff)
        mass_cutoff (float, optional): Minimum molecular mass to include (molecules with mass >= cutoff)
        verbose (bool): Whether to print detailed loading information
        
    Returns:
        List[Any]: List of filtered molecule objects
    
    Raises:
        FileNotFoundError: If pickle file doesn't exist
        pickle.UnpicklingError: If file is corrupted or invalid
    """
    data = []
    try:
        with open(pickle_path, 'rb') as f:
            while True:
                try:
                    data.append(pickle.load(f))
                except EOFError:
                    break
        
        # ✅ FIX: Handle the data structure properly
        molecules = []
        for item in data:
            if isinstance(item, list):
                molecules.extend(item)  # Extend if it's a list of molecules
            elif isinstance(item, dict):
                molecules.extend(list(item.values()))  # Extend if it's a dict of molecules
            else:
                molecules.append(item)  # Append single molecule
        
        # Apply filtering if cutoffs are specified
        original_count = len(molecules)
        if ea_cutoff is not None or mass_cutoff is not None:
            filtered_molecules = []
            ea_filtered_count = 0
            mass_filtered_count = 0
            both_filtered_count = 0
            
            for i, mol in enumerate(molecules):
                # Check Ea cutoff (include if Ea <= cutoff)
                ea_valid = True
                if ea_cutoff is not None:
                    mol_ea = getattr(mol, 'Ea', None)
                    if mol_ea is not None:
                        ea_valid = mol_ea <= ea_cutoff
                        if not ea_valid:
                            ea_filtered_count += 1
                    else:
                        # If no Ea data, include by default
                        ea_valid = True
                
                # Check mass cutoff (include if mass >= cutoff)
                mass_valid = True
                if mass_cutoff is not None:
                    try:
                        # Get RDKit molecule object
                        if hasattr(mol, 'molecule'):
                            rdkit_mol = mol.molecule
                        else:
                            # Try to create from SMILES if available
                            rdkit_mol = Chem.MolFromSmiles(mol.smile)
                        
                        if rdkit_mol is not None:
                            mol_mass = rdMolDescriptors.CalcExactMolWt(rdkit_mol)
                            mass_valid = mol_mass >= mass_cutoff
                            if not mass_valid:
                                mass_filtered_count += 1
                        else:
                            if verbose:
                                print(f"Warning: Could not calculate mass for molecule {getattr(mol, 'smile', 'unknown')}")
                            mass_valid = False
                            mass_filtered_count += 1
                    except Exception as e:
                        if verbose:
                            print(f"Warning: Error calculating mass for molecule {i}: {e}")
                        mass_valid = False
                        mass_filtered_count += 1
                
                # Count molecules filtered by both criteria
                if not ea_valid and not mass_valid:
                    both_filtered_count += 1
                
                # Include molecule if it passes both filters
                if ea_valid and mass_valid:
                    filtered_molecules.append(mol)
            
            filtered_count = len(filtered_molecules)
            molecules = filtered_molecules
            
            # Return molecules and filtering statistics
            if not verbose:
                # Return tuple: (molecules, stats_dict) when filtering is applied
                return molecules, {
                    'original_count': original_count,
                    'filtered_count': filtered_count,
                    'ea_cutoff': ea_cutoff,
                    'mass_cutoff': mass_cutoff,
                    'ea_filtered': ea_filtered_count,
                    'mass_filtered': mass_filtered_count
                }
            else:
                # Print detailed stats in verbose mode
                print(f"\n📊 FILTERING RESULTS:")
                print(f"  Before filtering: {original_count} molecules")
                print(f"  After filtering: {filtered_count} molecules")
                print(f"  Removed total: {original_count - filtered_count} molecules")
                if ea_cutoff is not None:
                    print(f"  Removed by Ea filter (>{ea_cutoff}): {ea_filtered_count} molecules")
                if mass_cutoff is not None:
                    print(f"  Removed by mass filter (<{mass_cutoff}): {mass_filtered_count} molecules")
                return molecules, None
        
        # No filtering applied - return molecules and None for stats
        return molecules, None
        
    except FileNotFoundError:
        print(f"❌ Error: Pickle file not found at {pickle_path}")
        sys.exit(1)
    except pickle.UnpicklingError:
        print(f"❌ Error: Invalid or corrupted pickle file at {pickle_path}")
        sys.exit(1)
    except AttributeError as e:
        print(f"❌ Error: Loaded object(s) missing required attributes: {str(e)}")
        sys.exit(1)
    except Exception as e:
        print(f"❌ Unexpected error loading pickle file: {str(e)}")
        import traceback
        traceback.print_exc()
        sys.exit(1)

class MoleculePathway:
    """Class to store molecule information with its reaction pathway."""
    def __init__(self, molecule, iteration: int):
        self.molecule = molecule
        self.iteration = iteration
        self.smile = molecule.smile
        self.parents = [molecule.parents[-1]] if hasattr(molecule, 'parents') and molecule.parents else []
        self.Ea = molecule.Ea if hasattr(molecule, 'Ea') else None
        self.deltaE = molecule.deltaE if hasattr(molecule, 'deltaE') else None
        self.optimal_parent = None
        self.molFormula = None

def find_optimal_parent(pathway: MoleculePathway, possible_parents: Set[MoleculePathway]) -> MoleculePathway:
    """
    Find the parent pathway with the lowest activation barrier (Ea).
    
    Args:
        pathway: Current molecule pathway
        possible_parents: Set of possible parent pathways
        
    Returns:
        MoleculePathway: Parent pathway with lowest Ea, or None if no valid parents
    """
    min_Ea = inf
    optimal_parent = None
    
    for parent in possible_parents:
        parent_Ea = parent.Ea if parent.Ea is not None else 0
        
        if parent_Ea < min_Ea:
            min_Ea = parent_Ea
            optimal_parent = parent
    
    return optimal_parent

def process_iterations(root_file: str, iteration_files: List[str], ea_cutoff: float = None, mass_cutoff: float = None) -> Tuple[List[MoleculePathway], Dict[str, List[MoleculePathway]], Dict[str, Set[MoleculePathway]]]:
    """Process molecules and determine optimal pathways based on activation barriers."""
    ordered_pathways = []
    smile_pathways = defaultdict(list)
    all_parent_connections = defaultdict(set)
    
    # Track formula occurrences to ensure uniqueness
    formula_by_smile = {}
    formula_counter = defaultdict(int)
    
    # Helper function to get unique molecular formula
    def get_unique_formula(mol, smile):
        # If we've seen this smile before, return the cached formula
        if smile in formula_by_smile:
            return formula_by_smile[smile]
            
        # Otherwise calculate new formula
        base_formula = rdMolDescriptors.CalcMolFormula(mol.molecule)
        formula_counter[base_formula] += 1
        
        # If this is the first occurrence, use the base formula
        if formula_counter[base_formula] == 1:
            unique_formula = base_formula
        else:
            # Otherwise append a counter
            unique_formula = f"{base_formula}_{formula_counter[base_formula]}"
            
        # Cache the result for future use
        formula_by_smile[smile] = unique_formula
        return unique_formula
    
    # Process root molecule(s) - iteration 0
    result = load_molecules_from_pickle(root_file, ea_cutoff, mass_cutoff)
    if isinstance(result, tuple):
        root_molecules, _ = result
    else:
        root_molecules = result
        
    for mol in root_molecules:
        pathway = MoleculePathway(mol, iteration=0)
        pathway.molFormula = get_unique_formula(mol, mol.smile)
        ordered_pathways.append(pathway)
        smile_pathways[mol.smile].append(pathway)
    
    # Process each iteration file in order
    for iter_num, iter_file in enumerate(iteration_files, 1):
        result = load_molecules_from_pickle(iter_file, ea_cutoff, mass_cutoff)
        if isinstance(result, tuple):
            iter_molecules, _ = result
        else:
            iter_molecules = result
        
        for mol in iter_molecules:
            # print(f"Processing molecule from iteration {iter_num}: {len(mol.parents)}")
            pathway = MoleculePathway(mol, iteration=iter_num)
            pathway.molFormula = get_unique_formula(mol, mol.smile)
            
            # Find all possible parents from previous iterations
            all_possible_parents = set()
            for parent in pathway.parents:
                # Add check for smile attribute and generate if missing
                if not hasattr(parent, 'smile'):
                    try:
                        # Generate SMILES from parent molecule's structure
                        parent.smile = Chem.MolToSmiles(parent)
                        # print(f"Generated SMILES for parent: {parent.smile}")
                    except Exception as e:
                        print(f"Warning: Could not generate SMILES for parent molecule: {str(e)}")
                        continue
                        
                if parent.smile in smile_pathways:
                    all_possible_parents.update(smile_pathways[parent.smile])
            
            # Find optimal parent based on activation barrier
            optimal_parent = find_optimal_parent(pathway, all_possible_parents)
            pathway.optimal_parent = optimal_parent
            
            # Store all parent connections for reference
            all_parent_connections[pathway.smile].update(all_possible_parents)
            
            ordered_pathways.append(pathway)
            smile_pathways[mol.smile].append(pathway)
    
    # Print pathway statistics
    print("\nPathway Analysis:")
    for smile, pathways in smile_pathways.items():
        if len(all_parent_connections[smile]) > 0:
            # print(f"\nMolecule {smile}:")
            # print(f"Molecular formula: {pathways[0].molFormula}")
            
            # Group all possible parents by their Ea values
            parents_by_Ea = defaultdict(list)
            for parent in all_parent_connections[smile]:
                for pathway in pathways:
                    if pathway.Ea is not None:
                        parents_by_Ea[pathway.Ea].append(parent.smile)
            
            if parents_by_Ea:
                print("Parent molecules by activation barrier:")
                for Ea, parent_smiles in sorted(parents_by_Ea.items()):
                    print(f"  Ea = {round(Ea, 2)}: {len(set(parent_smiles))} parent(s)")
                
                # Print optimal pathway
                optimal_pathway = min(pathways, key=lambda p: p.Ea if p.Ea is not None else 0)
                print(f"Selected optimal pathway: Ea = {round(optimal_pathway.Ea, 2) if optimal_pathway.Ea is not None else 'None'}")
    
    return ordered_pathways, smile_pathways, all_parent_connections

def makeNetworkxGraph(ordered_pathways, smile_pathways, all_parent_connections, verbose=False):
    G = nx.DiGraph()
    
    # Group pathways by SMILES
    for smile, pathways in smile_pathways.items():
        if verbose and len(pathways) > 1:
            print(f"Multiple pathways for {smile}: {len(pathways)}")
        
        # Use the pathway with minimum iteration (closest to root)
        best_pathway = min(pathways, key=lambda p: p.iteration)
        
        # ✅ FIND SOURCE NAME from pathway's molecule
        source_name = 'Unknown'
        for pathway in pathways:
            if hasattr(pathway.molecule, 'source_name'):
                source_name = pathway.molecule.source_name
                break
        
        # ✅ FIXED: Include source_name in node attributes
        node_attrs = {
            'smile': smile,
            'iteration': best_pathway.iteration,
            'molFormula': best_pathway.molFormula,
            'optimal_parent': best_pathway.optimal_parent.smile if best_pathway.optimal_parent else 'N/A',
            # ✅ ADD: Include source_name
            'source_name': source_name,
            # Convert lists to comma-separated strings
            'all_iterations': ','.join(map(str, [p.iteration for p in pathways])),
            'all_parents': ','.join([p.optimal_parent.smile for p in pathways if p.optimal_parent]),
            'pathway_count': len(pathways),
            'appears_in_multiple_contexts': len(pathways) > 1
        }
        
        G.add_node(smile, **node_attrs)
    
    # Add edges with attributes
    # Build a mapping of (parent_smile, child_smile) -> pathway with that specific parent-child relationship
    parent_child_pathways = {}
    for pathway in ordered_pathways:
        if pathway.optimal_parent:
            key = (pathway.optimal_parent.smile, pathway.smile)
            # Store the pathway that has this specific parent as optimal parent
            parent_child_pathways[key] = pathway
    
    # Now add edges with the correct Ea for each parent-child pair
    for pathway in ordered_pathways:
        if pathway.optimal_parent:
            edge_attrs = {
                'Ea': pathway.Ea if pathway.Ea is not None else 'N/A',
                'reaction_type': 'optimal_pathway',
                'deltaE': pathway.deltaE if pathway.deltaE is not None else 'N/A'
            }
            
            G.add_edge(pathway.optimal_parent.smile, pathway.smile, **edge_attrs)
        
        # Add all possible parent connections (not just optimal)
        for parent in all_parent_connections[pathway.smile]:
            if parent != pathway.optimal_parent:
                # Find the pathway where this parent was the optimal parent
                # This pathway will have the correct Ea for this parent-child relationship
                key = (parent.smile, pathway.smile)
                
                if key in parent_child_pathways:
                    # Use Ea from the pathway where this parent was optimal
                    specific_pathway = parent_child_pathways[key]
                    alt_edge_attrs = {
                        'reaction_type': 'alternative_pathway',
                        'Ea': specific_pathway.Ea if specific_pathway.Ea is not None else 'N/A',
                        'deltaE': specific_pathway.deltaE if specific_pathway.deltaE is not None else 'N/A'
                    }
                else:
                    # Fallback: use the current pathway's Ea (may not be accurate)
                    alt_edge_attrs = {
                        'reaction_type': 'alternative_pathway',
                        'Ea': pathway.Ea if pathway.Ea is not None else 'N/A',
                        'deltaE': pathway.deltaE if pathway.deltaE is not None else 'N/A'
                    }
                
                G.add_edge(parent.smile, pathway.smile, **alt_edge_attrs)
    
    # Add graph metadata
    G.graph['name'] = 'Reaction Network'
    G.graph['description'] = 'Network of molecular reactions and pathways'
    G.graph['created'] = datetime.now().isoformat()
    
    # Create an undirected copy for some metrics
    G_undir = G.to_undirected() if not nx.is_directed(G) else G.to_undirected()
    
    # Get centrality measures if graph is not empty
    if len(G) > 0:
        try:
            # 1. Degree Centrality
            degree_centrality = nx.degree_centrality(G)
            nx.set_node_attributes(G, degree_centrality, "degree_centrality")
            if verbose:
                most_central_degree = sorted(degree_centrality.items(), key=lambda x: x[1], reverse=True)[:5]
                print("\nMost central molecules (by degree centrality):")
                for molecule, centrality in most_central_degree:
                    print(f"  {molecule}: {centrality:.4f} - Formula: {G.nodes[molecule]['molFormula']}")
        except Exception as e:
            if verbose:
                print(f"Could not calculate degree centrality: {e}")
            
        # 2. Closeness Centrality (use undirected for disconnected graphs)
        try:
            closeness_centrality = nx.closeness_centrality(G_undir)
            nx.set_node_attributes(G, closeness_centrality, "closeness_centrality")
            if verbose:
                most_central_closeness = sorted(closeness_centrality.items(), key=lambda x: x[1], reverse=True)[:5]
                print("\nMost central molecules (by closeness centrality):")
                for molecule, centrality in most_central_closeness:
                    print(f"  {molecule}: {centrality:.4f} - Formula: {G.nodes[molecule]['molFormula']}")
        except Exception as e:
            if verbose:
                print(f"Could not calculate closeness centrality: {e}")
        
        # 3. Betweenness Centrality
        try:
            betweenness_centrality = nx.betweenness_centrality(G)
            nx.set_node_attributes(G, betweenness_centrality, "betweenness_centrality")
            if verbose:
                most_central_betweenness = sorted(betweenness_centrality.items(), key=lambda x: x[1], reverse=True)[:5]
                print("\nMost central molecules (by betweenness centrality):")
                for molecule, centrality in most_central_betweenness:
                    print(f"  {molecule}: {centrality:.4f} - Formula: {G.nodes[molecule]['molFormula']}")
        except Exception as e:
            if verbose:
                print(f"Could not calculate betweenness centrality: {e}")
        
        # 4. Eigenvector Centrality
        try:
            eigenvector_centrality = nx.eigenvector_centrality_numpy(G_undir)
            nx.set_node_attributes(G, eigenvector_centrality, "eigenvector_centrality")
            if verbose:
                most_central_eigenvector = sorted(eigenvector_centrality.items(), key=lambda x: x[1], reverse=True)[:5]
                print("\nMost central molecules (by eigenvector centrality):")
                for molecule, centrality in most_central_eigenvector:
                    print(f"  {molecule}: {centrality:.4f} - Formula: {G.nodes[molecule]['molFormula']}")
        except Exception as e:
            if verbose:
                print(f"Could not calculate eigenvector centrality: {e}")
        
        # 5. Page Rank
        try:
            pagerank = nx.pagerank(G)
            nx.set_node_attributes(G, pagerank, "pagerank")
            if verbose:
                most_central_pagerank = sorted(pagerank.items(), key=lambda x: x[1], reverse=True)[:5]
                print("\nMost central molecules (by PageRank):")
                for molecule, centrality in most_central_pagerank:
                    print(f"  {molecule}: {centrality:.4f} - Formula: {G.nodes[molecule]['molFormula']}")
        except Exception as e:
            if verbose:
                print(f"Could not calculate PageRank: {e}")
        
    return G


def analyze_graph_node_statistics(G, verbose=True, return_dataframe=False):
    """
    Analyze graph nodes and provide statistics based on molecular properties.
    
    Args:
        G (nx.DiGraph): NetworkX directed graph with molecule nodes
        verbose (bool): Whether to print detailed statistics
        return_dataframe (bool): Whether to return statistics as pandas DataFrame
        
    Returns:
        dict or pd.DataFrame: Statistics dictionary or DataFrame containing:
            - total_nodes: Total number of nodes in the graph
            - carbon_distribution: Dictionary mapping carbon count to number of molecules
            - molecules_by_carbon: Dictionary mapping carbon count to list of SMILES
            - pathways_by_carbon: Dictionary mapping carbon count to total incoming edges
            - invalid_smiles: List of nodes with invalid SMILES strings
    """
    from collections import defaultdict
    
    if len(G) == 0:
        if verbose:
            print("Graph is empty - no nodes to analyze")
        return {'total_nodes': 0, 'carbon_distribution': {}, 'molecules_by_carbon': {}, 'pathways_by_carbon': {}, 'invalid_smiles': []}
    
    # Initialize data structures
    carbon_distribution = defaultdict(int)
    molecules_by_carbon = defaultdict(list)
    pathways_by_carbon = defaultdict(int)  # Total incoming edges for each carbon count
    invalid_smiles = []
    
    # Analyze each node
    for node in G.nodes():
        smile = node  # Node identifier is the SMILES string
        
        try:
            # Parse SMILES to get molecule
            mol = Chem.MolFromSmiles(smile)
            
            if mol is None:
                invalid_smiles.append(smile)
                continue
            
            # Count carbon atoms
            carbon_count = sum(1 for atom in mol.GetAtoms() if atom.GetSymbol() == 'C')
            
            # Count incoming edges (pathways leading to formation)
            in_degree = G.in_degree(node)
            
            # Update statistics
            carbon_distribution[carbon_count] += 1
            molecules_by_carbon[carbon_count].append(smile)
            pathways_by_carbon[carbon_count] += in_degree
            
        except Exception as e:
            if verbose:
                print(f"Error processing SMILES '{smile}': {e}")
            invalid_smiles.append(smile)
    
    # Convert defaultdict to regular dict for cleaner output
    carbon_distribution = dict(sorted(carbon_distribution.items()))
    molecules_by_carbon = dict(sorted(molecules_by_carbon.items()))
    pathways_by_carbon = dict(sorted(pathways_by_carbon.items()))
    
    # Prepare statistics dictionary
    stats = {
        'total_nodes': len(G),
        'carbon_distribution': carbon_distribution,
        'molecules_by_carbon': molecules_by_carbon,
        'pathways_by_carbon': pathways_by_carbon,
        'invalid_smiles': invalid_smiles,
        'valid_nodes': len(G) - len(invalid_smiles),
        'total_pathways': sum(pathways_by_carbon.values())
    }
    
    # Print statistics if verbose
    if verbose:
        print("\n" + "="*80)
        print("GRAPH NODE STATISTICS")
        print("="*80)
        print(f"\nTotal Nodes: {stats['total_nodes']}")
        print(f"Valid Molecules: {stats['valid_nodes']}")
        print(f"Total Formation Pathways: {stats['total_pathways']}")
        if invalid_smiles:
            print(f"Invalid SMILES: {len(invalid_smiles)}")
        
        print("\n" + "-"*80)
        print("CARBON DISTRIBUTION WITH FORMATION PATHWAYS")
        print("-"*80)
        print(f"{'Carbon':<8} {'Molecules':<12} {'Percentage':<12} {'Formation':<15} {'Avg Pathways':<15}")
        print(f"{'Count':<8} {'Count':<12} {'':<12} {'Pathways':<15} {'per Molecule':<15}")
        print("-"*80)
        
        for carbon_count in sorted(carbon_distribution.keys()):
            mol_count = carbon_distribution[carbon_count]
            pathways = pathways_by_carbon.get(carbon_count, 0)
            percentage = (mol_count / stats['valid_nodes']) * 100 if stats['valid_nodes'] > 0 else 0
            avg_pathways = pathways / mol_count if mol_count > 0 else 0
            print(f"{carbon_count:<8} {mol_count:<12} {percentage:>6.2f}%      {pathways:<15} {avg_pathways:<15.2f}")
        
        print("-"*80)
        print(f"{'Total':<8} {stats['valid_nodes']:<12} {'100.00%':>7}      {stats['total_pathways']:<15}")
        print("="*80 + "\n")
        
        # Print some example molecules for each carbon count (if verbose)
        if verbose and len(carbon_distribution) > 0:
            print("\nSAMPLE MOLECULES BY CARBON COUNT:")
            print("-"*80)
            for carbon_count in sorted(molecules_by_carbon.keys())[:10]:  # Show first 10 carbon counts
                mols = molecules_by_carbon[carbon_count]
                sample_size = min(3, len(mols))
                print(f"\nC{carbon_count} ({len(mols)} molecules) - Examples:")
                for smile in mols[:sample_size]:
                    # Get molecular formula if available
                    formula = G.nodes[smile].get('molFormula', 'N/A') if smile in G.nodes else 'N/A'
                    print(f"  - {smile} (Formula: {formula})")
                if len(mols) > sample_size:
                    print(f"  ... and {len(mols) - sample_size} more")
            print("="*80 + "\n")
    
    # Return as DataFrame if requested
    if return_dataframe:
        import pandas as pd
        df_data = []
        for carbon_count, mol_count in carbon_distribution.items():
            percentage = (mol_count / stats['valid_nodes']) * 100 if stats['valid_nodes'] > 0 else 0
            pathways = pathways_by_carbon.get(carbon_count, 0)
            avg_pathways = pathways / mol_count if mol_count > 0 else 0
            df_data.append({
                'Carbon_Count': carbon_count,
                'Number_of_Molecules': mol_count,
                'Percentage': percentage,
                'Total_Formation_Pathways': pathways,
                'Avg_Pathways_per_Molecule': avg_pathways
            })
        df = pd.DataFrame(df_data)
        return stats, df
    
    return stats


def process_combined_graph(base_path, root_molecules, graphs_dir, timestamp, ea_cutoff=None, mass_cutoff=None, verbose=False):
    """Process all root molecules together to create a combined graph with proper iteration control."""
    
    # Print selection parameters
    print("\n" + "="*80)
    print("GRAPH CREATION PARAMETERS")
    print("="*80)
    if ea_cutoff is not None:
        print(f"  Activation Energy (Ea) cutoff: <= {ea_cutoff} kcal/mol")
    else:
        print(f"  Activation Energy (Ea) cutoff: None (all molecules included)")
    if mass_cutoff is not None:
        print(f"  Molecular Mass cutoff: >= {mass_cutoff} Da")
    else:
        print(f"  Molecular Mass cutoff: None (all molecules included)")
    print("="*80 + "\n")
    
    # Initialize empty lists to collect all molecules
    all_root_molecules = []
    all_filtering_stats = []
    # Group iteration files by their intended iteration level
    iteration_files_by_level = {1: [], 2: [], 3: []}
    
    # Combine all molecules from different root files
    for mol_data in root_molecules:
        # Load molecules from this root file with filtering
        root_file = mol_data["root_file"]
        result = load_molecules_from_pickle(root_file, ea_cutoff, mass_cutoff, verbose=verbose)
        
        # Handle return value (could be tuple or just list)
        if isinstance(result, tuple):
            root_mols, filter_stats = result
            if filter_stats:
                filter_stats['source'] = mol_data['name']
                filter_stats['file_type'] = 'root'
                all_filtering_stats.append(filter_stats)
        else:
            root_mols = result
        
        # Add source info to each molecule
        for mol in root_mols:
            mol.source_name = mol_data["name"]
        
        # Add to combined list
        all_root_molecules.extend(root_mols)
        
        # Group iteration files by their intended level (not sequential)
        iteration_files = mol_data["iteration_files"]
        for i, iter_file in enumerate(iteration_files[:3], 1):  # Only take first 3
            if i <= 3:
                iteration_files_by_level[i].append(iter_file)
    
    # Save combined root molecules to a temporary pickle file
    combined_root_file = base_path / "temp_combined_root.pickle"
    with open(combined_root_file, 'wb') as f:
        for root in all_root_molecules:
            pickle.dump(root, f)
    
    # Process with controlled iteration assignment
    ordered_pathways, smile_pathways, all_parent_connections, iter_stats = process_iterations_with_controlled_iterations(
        str(combined_root_file), iteration_files_by_level, max_iterations=3, ea_cutoff=ea_cutoff, mass_cutoff=mass_cutoff, verbose=verbose
    )
    
    # Combine all filtering statistics
    all_filtering_stats.extend(iter_stats)
    
    # Print filtering summary if any filtering was applied
    if all_filtering_stats and (ea_cutoff is not None or mass_cutoff is not None):
        print("\n" + "="*80)
        print("FILTERING SUMMARY")
        print("="*80)
        total_original = sum(s['original_count'] for s in all_filtering_stats)
        total_filtered = sum(s['filtered_count'] for s in all_filtering_stats)
        total_removed = total_original - total_filtered
        
        print(f"Total molecules before filtering: {total_original}")
        print(f"Total molecules after filtering:  {total_filtered}")
        print(f"Total molecules removed:          {total_removed} ({100*total_removed/total_original:.1f}%)")
        
        if ea_cutoff is not None:
            total_ea_filtered = sum(s['ea_filtered'] for s in all_filtering_stats)
            print(f"  Removed by Ea filter (>{ea_cutoff}): {total_ea_filtered}")
        if mass_cutoff is not None:
            total_mass_filtered = sum(s['mass_filtered'] for s in all_filtering_stats)
            print(f"  Removed by mass filter (<{mass_cutoff}): {total_mass_filtered}")
        print("="*80 + "\n")

    # Create the network graph
    nx_graph = makeNetworkxGraph(
        ordered_pathways, smile_pathways, all_parent_connections, verbose=verbose
    )

    # Validate iteration levels (silent unless verbose)
    if verbose:
        debug_iteration_levels(nx_graph, "combined")

    # Save graph to file formats
    combined_dir = graphs_dir / f"combined_{timestamp}"
    combined_dir.mkdir(exist_ok=True)

    # Perform analysis silently
    if verbose:
        print("\nPerforming cross-metric analysis for combined graph...")
    cross_metric_dir = analyze_cross_metric_centrality(nx_graph, combined_dir, "combined")
    
    graph_file = combined_dir / f"reaction_network_combined.graphml"
    nx.write_graphml(nx_graph, str(graph_file))
    
    # Save Gephi compatible format
    gephi_file = combined_dir / f"reaction_network_combined.gexf"
    nx.write_gexf(nx_graph, str(gephi_file))

    # Calculate and save Laplacian matrix
    laplacian_matrix = save_laplacian_matrix(nx_graph, combined_dir, "combined")
    
    # Save molecule images for centrality analysis
    centrality_dir = save_centrality_visualizations(nx_graph, combined_dir, "combined")

    # Clean up temporary file
    if combined_root_file.exists():
        os.remove(combined_root_file)
        
    return nx_graph

def process_iterations_with_controlled_iterations(root_file: str, iteration_files_by_level: dict, max_iterations: int = 3, ea_cutoff: float = None, mass_cutoff: float = None, verbose: bool = False):
    """
    Process molecules with strict iteration level control and filtering.
    
    Args:
        root_file: Path to root molecules file
        iteration_files_by_level: Dict mapping iteration level to list of files
        max_iterations: Maximum iteration level allowed
        verbose: Whether to print detailed processing information
        
    Returns:
        Tuple of (ordered_pathways, smile_pathways, all_parent_connections)
    """
    ordered_pathways = []
    smile_pathways = defaultdict(list)
    all_parent_connections = defaultdict(set)
    
    # Track formula occurrences to ensure uniqueness
    formula_by_smile = {}
    formula_counter = defaultdict(int)
    
    def get_unique_formula(mol, smile):
        if smile in formula_by_smile:
            return formula_by_smile[smile]
            
        base_formula = rdMolDescriptors.CalcMolFormula(mol.molecule)
        formula_counter[base_formula] += 1
        
        if formula_counter[base_formula] == 1:
            unique_formula = base_formula
        else:
            unique_formula = f"{base_formula}_{formula_counter[base_formula]}"
            
        formula_by_smile[smile] = unique_formula
        return unique_formula
    
    # Process root molecule(s) - iteration 0
    all_filtering_stats = []
    result = load_molecules_from_pickle(root_file, ea_cutoff, mass_cutoff, verbose=verbose)
    if isinstance(result, tuple):
        root_molecules, filter_stats = result
        if filter_stats:
            filter_stats['iteration'] = 0
            filter_stats['file_type'] = 'root'
            all_filtering_stats.append(filter_stats)
    else:
        root_molecules = result
        
    for mol in root_molecules:
        pathway = MoleculePathway(mol, iteration=0)
        pathway.molFormula = get_unique_formula(mol, mol.smile)
        ordered_pathways.append(pathway)
        smile_pathways[mol.smile].append(pathway)
    
    # Process each iteration level separately
    for iteration_level in range(1, max_iterations + 1):
        if iteration_level not in iteration_files_by_level:
            if verbose:
                print(f"No files found for iteration level {iteration_level}")
            continue
            
        files_for_this_level = iteration_files_by_level[iteration_level]
        
        # Process all files for this iteration level
        for iter_file in files_for_this_level:
            try:
                result = load_molecules_from_pickle(iter_file, ea_cutoff, mass_cutoff, verbose=verbose)
                if isinstance(result, tuple):
                    iter_molecules, filter_stats = result
                    if filter_stats:
                        filter_stats['iteration'] = iteration_level
                        filter_stats['file_type'] = 'iteration'
                        filter_stats['file'] = iter_file
                        all_filtering_stats.append(filter_stats)
                else:
                    iter_molecules = result
                
                for mol in iter_molecules:
                    # FORCE iteration to be the current level
                    pathway = MoleculePathway(mol, iteration=iteration_level)
                    pathway.molFormula = get_unique_formula(mol, mol.smile)
                    
                    # Validate iteration level
                    if iteration_level > max_iterations:
                        print(f"    ERROR: Skipping molecule with iteration {iteration_level} > max ({max_iterations})")
                        continue
                    
                    # Find parents from PREVIOUS iterations only
                    all_possible_parents = set()
                    for parent in pathway.parents:
                        if not hasattr(parent, 'smile'):
                            try:
                                parent.smile = Chem.MolToSmiles(parent)
                            except Exception as e:
                                print(f"    Warning: Could not generate SMILES for parent: {e}")
                                continue
                                
                        if parent.smile in smile_pathways:
                            # Only consider parents from strictly previous iterations
                            valid_parents = [p for p in smile_pathways[parent.smile] 
                                           if p.iteration < iteration_level]
                            all_possible_parents.update(valid_parents)
                    
                    # Find optimal parent
                    optimal_parent = find_optimal_parent(pathway, all_possible_parents)
                    pathway.optimal_parent = optimal_parent
                    
                    # Store connections
                    all_parent_connections[pathway.smile].update(all_possible_parents)
                    
                    ordered_pathways.append(pathway)
                    smile_pathways[mol.smile].append(pathway)
                    
            except Exception as e:
                print(f"  Error processing file {iter_file}: {e}")
                continue
    
    # Final validation (silent unless there are issues)
    if verbose:
        print("\nFinal iteration validation:")
    iteration_counts = defaultdict(int)
    invalid_pathways = []
    
    for pathway in ordered_pathways:
        iteration_counts[pathway.iteration] += 1
        if pathway.iteration > max_iterations:
            invalid_pathways.append(pathway)
    
    if verbose:
        for iteration in sorted(iteration_counts.keys()):
            status = "✓" if iteration <= max_iterations else "❌"
            print(f"  {status} Iteration {iteration}: {iteration_counts[iteration]} molecules")
    
    # Remove invalid pathways
    if invalid_pathways:
        if verbose:
            print(f"\n❌ REMOVING {len(invalid_pathways)} molecules with invalid iterations")
        ordered_pathways = [p for p in ordered_pathways if p.iteration <= max_iterations]
        
        # Rebuild dictionaries
        smile_pathways = defaultdict(list)
        all_parent_connections = defaultdict(set)
        
        for pathway in ordered_pathways:
            smile_pathways[pathway.smile].append(pathway)
            # Rebuild connections for valid pathways only
            for parent_pathway in ordered_pathways:
                if parent_pathway.iteration < pathway.iteration:
                    for parent in pathway.parents:
                        if hasattr(parent, 'smile') and parent.smile == parent_pathway.smile:
                            all_parent_connections[pathway.smile].add(parent_pathway)
    
    return ordered_pathways, smile_pathways, all_parent_connections, all_filtering_stats

def debug_iteration_levels(nx_graph, mol_name):
    """Debug function to check iteration levels in graph"""
    print(f"\n=== Debug Iteration Levels for {mol_name} ===")
    
    iteration_counts = {}
    problematic_nodes = []
    
    for node in nx_graph.nodes():
        iteration = nx_graph.nodes[node].get('iteration', 0)
        if iteration not in iteration_counts:
            iteration_counts[iteration] = 0
        iteration_counts[iteration] += 1
        
        if iteration > 3:
            problematic_nodes.append((node, iteration))
    
    for iteration in sorted(iteration_counts.keys()):
        status = "✅" if iteration <= 3 else "❌"
        print(f"{status} Iteration {iteration}: {iteration_counts[iteration]} nodes")
    
    if problematic_nodes:
        print(f"\n❌ ERROR: Found {len(problematic_nodes)} nodes with iteration > 3!")
        for node, iter_val in problematic_nodes[:5]:
            formula = nx_graph.nodes[node].get('molFormula', 'Unknown')
            print(f"    {node[:50]} (Formula: {formula}, Iteration: {iter_val})")
        return False
    else:
        print("✅ All iteration levels are within expected range (0-3)")
        return True

def process_individual_graph(mol_data, graphs_dir, timestamp, ea_cutoff=None, mass_cutoff=None):
    """Process an individual root molecule to create a graph."""
    mol_name = mol_data["name"]
    print(f"\nProcessing individual graph for {mol_name}...")
    
    # Create directory for this molecule
    mol_dir = graphs_dir / f"{mol_name}_{timestamp}"
    mol_dir.mkdir(exist_ok=True)
    
    # Process iterations for this molecule
    root_file = mol_data["root_file"]
    iteration_files = mol_data["iteration_files"]
    
    ordered_pathways, smile_pathways, all_parent_connections = process_iterations(
        root_file, iteration_files, ea_cutoff, mass_cutoff
    )

    # Create the network graph
    nx_graph = makeNetworkxGraph(
        ordered_pathways, smile_pathways, all_parent_connections
    )

    # Save graph to file formats
    graph_file = mol_dir / f"reaction_network_{mol_name}.graphml"
    nx.write_graphml(nx_graph, str(graph_file))
    print(f"{mol_name} graph saved to {graph_file}")
    
    # Save Gephi compatible format
    gephi_file = mol_dir / f"reaction_network_{mol_name}.gexf"
    nx.write_gexf(nx_graph, str(gephi_file))
    print(f"{mol_name} graph saved in Gephi format to {gephi_file}")

    # Calculate and save Laplacian matrix
    laplacian_matrix = save_laplacian_matrix(nx_graph, mol_dir, mol_name)
    
    # Save molecule images for centrality analysis
    print(f"\nGenerating centrality visualizations for {mol_name}...")
    centrality_dir = save_centrality_visualizations(nx_graph, mol_dir, mol_name)
    print(f"{mol_name} centrality visualizations saved to {centrality_dir}")
    
    # Add cross-metric analysis for this individual molecule
    print(f"\nPerforming cross-metric analysis for {mol_name}...")
    cross_metric_dir = analyze_cross_metric_centrality(nx_graph, mol_dir, mol_name)
    print(f"{mol_name} cross-metric analysis saved to {cross_metric_dir}")
    
    return nx_graph

def process_integrated_graphs(base_path, root_molecules, graphs_dir, timestamp):
    """
    Process individual graphs for each root molecule but allow products to be shared
    between different roots when appropriate connections exist.
    
    Args:
        base_path (Path): Base directory path
        root_molecules (list): List of dictionaries containing root molecule data
        graphs_dir (Path): Directory to save graph outputs
        timestamp (str): Timestamp string for consistent naming
    
    Returns:
        dict: Dictionary of NetworkX graphs by root molecule name
    """
    print("\n=== Processing Integrated Individual Graphs ===")
    
    # Step 1: First create the combined graph to get all possible pathways
    print("Creating combined graph to extract all possible reaction pathways...")
    
    # Initialize empty lists to collect all molecules
    all_root_molecules = []
    all_iteration_files = []
    
    # Combine all molecules from different root files
    for mol_data in root_molecules:
        # Load molecules from this root file
        root_file = mol_data["root_file"]
        result = load_molecules_from_pickle(root_file)
        if isinstance(result, tuple):
            root_mols, _ = result
        else:
            root_mols = result
        
        # Add source info to each molecule
        for mol in root_mols:
            mol.source_name = mol_data["name"]
        
        # Add to combined list
        all_root_molecules.extend(root_mols)
        
        # Load iteration files for this root
        for iter_file in mol_data["iteration_files"]:
            all_iteration_files.append(iter_file)
    
    # Save combined root molecules to a temporary pickle file
    combined_root_file = base_path / "temp_combined_root.pickle"
    with open(combined_root_file, 'wb') as f:
        for root in all_root_molecules:
            pickle.dump(root, f)
    
    print(f"Combined {len(all_root_molecules)} root molecules from {len(root_molecules)} sources")
    print(f"Using {len(all_iteration_files)} iteration files for combined processing")
    
    # Process all molecules together to build the full pathway map
    ordered_pathways, smile_pathways, all_parent_connections = process_iterations(
        str(combined_root_file), all_iteration_files
    )

    # Step 2: For each original root molecule, create an integrated graph
    integrated_graphs = {}
    
    for mol_data in root_molecules:
        mol_name = mol_data["name"]
        print(f"\nProcessing integrated graph for {mol_name}...")
        
        # Create directory for this molecule
        mol_dir = graphs_dir / f"{mol_name}_integrated_{timestamp}"
        mol_dir.mkdir(exist_ok=True)
        
        # Identify root molecules for this source
        root_smiles = set()
        for mol in all_root_molecules:
            if hasattr(mol, 'source_name') and mol.source_name == mol_name:
                root_smiles.add(mol.smile)
        
        print(f"Found {len(root_smiles)} root molecules for {mol_name}")
        
        # Extract all pathways connected to these root molecules
        connected_pathways = []
        connected_pathways_dict = {}
        
        # Helper function for recursive traversal
        def collect_connected_pathways(smile, visited=None):
            if visited is None:
                visited = set()
                
            if smile in visited:
                return
                
            visited.add(smile)
            
            # Add all pathways for this smile
            if smile in smile_pathways:
                for pathway in smile_pathways[smile]:
                    if pathway not in connected_pathways:
                        connected_pathways.append(pathway)
                        connected_pathways_dict[pathway.smile] = pathway
            
            # Recursively add child pathways
            children = set()
            for node in ordered_pathways:
                if node.optimal_parent and node.optimal_parent.smile == smile:
                    children.add(node.smile)
            
            for child in children:
                collect_connected_pathways(child, visited)
        
        # Start from each root molecule
        for root_smile in root_smiles:
            collect_connected_pathways(root_smile)
        
        print(f"Found {len(connected_pathways)} connected pathways for {mol_name}")
        
        # Create the network graph
        connected_smile_pathways = defaultdict(list)
        for pathway in connected_pathways:
            connected_smile_pathways[pathway.smile].append(pathway)
            
        # Extract related parent connections from the full set
        connected_parent_connections = defaultdict(set)
        for smile in connected_smile_pathways:
            if smile in all_parent_connections:
                connected_parent_connections[smile] = all_parent_connections[smile]
        
        # Create the network graph
        nx_graph = makeNetworkxGraph(
            connected_pathways, connected_smile_pathways, connected_parent_connections
        )
        
        # Add source tracking to nodes
        for node in nx_graph.nodes():
            # Mark nodes that originated from this root
            is_from_this_root = False
            if node in root_smiles:
                is_from_this_root = True
                
            # Determine origin sources
            origin_sources = set()
            for pathway in connected_smile_pathways[node]:
                if hasattr(pathway.molecule, 'source_name'):
                    origin_sources.add(pathway.molecule.source_name)
            
            # Update node attributes
            nx_graph.nodes[node]['origin'] = mol_name if is_from_this_root else "derived"
            nx_graph.nodes[node]['source_roots'] = ", ".join(sorted(origin_sources))
            nx_graph.nodes[node]['multiple_origins'] = len(origin_sources) > 1
        
        # Save graph to file formats with source information
        graph_file = mol_dir / f"integrated_network_{mol_name}.graphml"
        nx.write_graphml(nx_graph, str(graph_file))
        print(f"Integrated {mol_name} graph saved to {graph_file}")
        
        # Save Gephi compatible format
        gephi_file = mol_dir / f"integrated_network_{mol_name}.gexf"
        nx.write_gexf(nx_graph, str(gephi_file))
        print(f"Integrated {mol_name} graph saved in Gephi format to {gephi_file}")

        # Calculate and save Laplacian matrix
        laplacian_matrix = save_laplacian_matrix(nx_graph, mol_dir, f"{mol_name}_integrated")
        
        # Save molecule images for centrality analysis
        print(f"\nGenerating centrality visualizations for integrated {mol_name}...")
        centrality_dir = save_centrality_visualizations(nx_graph, mol_dir, f"{mol_name}_integrated")
        print(f"Integrated {mol_name} centrality visualizations saved to {centrality_dir}")
        
        # Add cross-metric analysis for this integrated molecule graph
        print(f"\nPerforming cross-metric analysis for integrated {mol_name}...")
        cross_metric_dir = analyze_cross_metric_centrality(nx_graph, mol_dir, f"{mol_name}_integrated")
        print(f"Integrated {mol_name} cross-metric analysis saved to {cross_metric_dir}")
        
        # Save to dictionary
        integrated_graphs[mol_name] = nx_graph
        
        # Create visualization showing molecules from different sources
        try:
            # Create a directory for source analysis
            source_dir = mol_dir / "source_analysis"
            source_dir.mkdir(exist_ok=True)
            
            # Find nodes with multiple origins
            multi_source_nodes = [node for node, attrs in nx_graph.nodes(data=True) 
                                 if 'multiple_origins' in attrs and attrs['multiple_origins']]
            
            if multi_source_nodes:
                print(f"Found {len(multi_source_nodes)} molecules with multiple origins")
                
                # Create visualization of shared molecules
                # Show top molecules (up to 9)
                vis_count = min(9, len(multi_source_nodes))
                
                # Create RDKit molecule objects
                mols = []
                legends = []
                
                for i, node in enumerate(multi_source_nodes[:vis_count]):
                    try:
                        mol = Chem.MolFromSmiles(node)
                        if mol is None:
                            continue
                        
                        # Add to molecules list
                        mols.append(mol)
                        
                        # Get node info
                        mol_formula = nx_graph.nodes[node]['molFormula']
                        sources = nx_graph.nodes[node]['source_roots']
                        
                        # Create legend
                        legend = f"{mol_formula}\nSources: {sources}\nSMILES: {node[:30]}"
                        legends.append(legend)
                        
                    except Exception as e:
                        print(f"Error processing molecule {node}: {str(e)}")
                        continue
                
                if mols:
                    # Create grid image
                    img = Draw.MolsToGridImage(
                        mols,
                        molsPerRow=3,  # 3x3 grid
                        subImgSize=(300, 300),
                        legends=legends,
                        useSVG=False,
                        returnPNG=False
                    )
                    
                    # Save image
                    img_file = source_dir / f"shared_molecules_{mol_name}.png"
                    img.save(str(img_file))
                    print(f"Saved visualization of shared molecules to {img_file}")
            
            # Create source statistics report
            source_stats = {}
            for node, attrs in nx_graph.nodes(data=True):
                if 'source_roots' in attrs:
                    sources = attrs['source_roots']
                    if sources not in source_stats:
                        source_stats[sources] = 0
                    source_stats[sources] += 1
            
            # Save source statistics
            stats_file = source_dir / f"source_statistics_{mol_name}.csv"
            stats_data = []
            for sources, count in sorted(source_stats.items(), key=lambda x: x[1], reverse=True):
                stats_data.append({
                    'Sources': sources,
                    'Count': count
                })
            pd.DataFrame(stats_data).to_csv(stats_file, index=False)
            print(f"Saved source statistics to {stats_file}")
            
            # Create HTML report
            html_file = source_dir / f"source_analysis_{mol_name}.html"
            
            html_content = [
                '<!DOCTYPE html>',
                '<html>',
                '<head>',
                f'    <title>Source Analysis for {mol_name}</title>',
                '    <style>',
                '        body { font-family: Arial, sans-serif; margin: 20px; }',
                '        h1, h2 { color: #2c3e50; }',
                '        .section { margin-bottom: 40px; }',
                '        img { max-width: 100%; border: 1px solid #ddd; }',
                '        table { border-collapse: collapse; width: 100%; margin-top: 20px; }',
                '        th, td { border: 1px solid #ddd; padding: 8px; text-align: left; }',
                '        th { background-color: #f2f2f2; }',
                '        .highlight { background-color: #e6f7ff; }',
                '    </style>',
                '</head>',
                '<body>',
                f'    <h1>Source Analysis for {mol_name}</h1>',
                '    <p>Analysis of molecules and their origins in the integrated reaction network.</p>'
            ]
            
            # Add shared molecules section
            if multi_source_nodes:
                html_content.extend([
                    '    <div class="section">',
                    '        <h2>Shared Molecules</h2>',
                    '        <p>These molecules appear in reaction pathways from multiple root sources.</p>'
                ])
                
                # Add image if available
                if (source_dir / f"shared_molecules_{mol_name}.png").exists():
                    html_content.append(
                        f'        <img src="shared_molecules_{mol_name}.png" alt="Shared molecules">'
                    )
                
                html_content.append('    </div>')
            
            # Add source statistics section
            html_content.extend([
                '    <div class="section">',
                '        <h2>Source Statistics</h2>',
                '        <p>Distribution of molecules by their source origins.</p>',
                '        <table>',
                '            <tr><th>Sources</th><th>Count</th><th>Percentage</th></tr>'
            ])
            
            # Calculate total nodes
            total_nodes = len(nx_graph.nodes())
            
            # Add rows for source stats
            for sources, count in sorted(source_stats.items(), key=lambda x: x[1], reverse=True):
                percentage = (count / total_nodes) * 100
                highlight = ' class="highlight"' if ',' in sources else ''
                
                html_content.append(
                    f'            <tr{highlight}><td>{sources}</td>'
                    f'<td>{count}</td>'
                    f'<td>{percentage:.1f}%</td></tr>'
                )
            
            html_content.extend([
                '        </table>',
                '    </div>',
                '</body>',
                '</html>'
            ])
            
            # Write HTML file
            with open(html_file, 'w') as f:
                f.write('\n'.join(html_content))
                
            print(f"Saved interactive source analysis to {html_file}")
            
        except Exception as e:
            print(f"Error creating source analysis: {str(e)}")
    
    # Clean up temporary file
    if combined_root_file.exists():
        os.remove(combined_root_file)
        
    return integrated_graphs

def extract_individual_graphs_from_combined(combined_graph, root_molecules, graphs_dir, timestamp, verbose=False, ea_cutoff=None, mass_cutoff=None):
    print("\n" + "="*80)
    print("EXTRACTING INDIVIDUAL GRAPHS FROM COMBINED NETWORK")
    print("="*80)
    
    extracted_graphs = {}
    summary_stats = []
    
    for mol_data in root_molecules:
        mol_name = mol_data["name"]
        
        # Find root nodes for this molecule
        root_nodes = []
        for node in combined_graph.nodes():
            node_data = combined_graph.nodes[node]
            if (node_data.get('iteration', 0) == 0 and 
                node_data.get('source_name') == mol_name):
                root_nodes.append(node)
        
        if not root_nodes:
            print(f"⚠️  WARNING: No root nodes found for {mol_name}")
            if verbose:
                print("Available source names in iteration 0:")
                for node in combined_graph.nodes():
                    node_data = combined_graph.nodes[node]
                    if node_data.get('iteration', 0) == 0:
                        source = node_data.get('source_name', 'None')
                        print(f"  Node: {node[:50]} -> Source: {source}")
            continue
        
        # Find all reachable nodes using graph traversal
        reachable_nodes = set()
        for root_node in root_nodes:
            reachable_from_root = get_all_reachable_nodes(combined_graph, root_node)
            reachable_nodes.update(reachable_from_root)
        
        # Extract subgraph containing only reachable nodes
        individual_subgraph = combined_graph.subgraph(reachable_nodes).copy()
        
        # Recalculate iterations relative to THIS graph's roots
        recalculate_iterations_relative_to_roots(individual_subgraph, root_nodes, mol_name, verbose=verbose)
        
        # 🔥 RECALCULATE CENTRALITY METRICS FOR THE EXTRACTED GRAPH
        # The centrality values from the combined graph are not valid for the extracted subgraph
        if len(individual_subgraph) > 0:
            try:
                # Create undirected version for some metrics
                G_undir = individual_subgraph.to_undirected()
                
                # Degree Centrality
                degree_centrality = nx.degree_centrality(individual_subgraph)
                nx.set_node_attributes(individual_subgraph, degree_centrality, "degree_centrality")
                
                # Closeness Centrality
                closeness_centrality = nx.closeness_centrality(G_undir)
                nx.set_node_attributes(individual_subgraph, closeness_centrality, "closeness_centrality")
                
                # Betweenness Centrality
                betweenness_centrality = nx.betweenness_centrality(individual_subgraph)
                nx.set_node_attributes(individual_subgraph, betweenness_centrality, "betweenness_centrality")
                
                # Eigenvector Centrality (may fail for some graphs)
                try:
                    eigenvector_centrality = nx.eigenvector_centrality(individual_subgraph, max_iter=1000)
                    nx.set_node_attributes(individual_subgraph, eigenvector_centrality, "eigenvector_centrality")
                except:
                    pass
                
                # PageRank
                try:
                    pagerank = nx.pagerank(individual_subgraph)
                    nx.set_node_attributes(individual_subgraph, pagerank, "pagerank")
                except:
                    pass
                    
                if verbose:
                    print(f"✓ Recalculated centrality metrics for {mol_name} extracted graph")
                    
            except Exception as e:
                print(f"⚠️  Warning: Could not recalculate some centrality metrics for {mol_name}: {e}")
        
        # Add metadata to track extraction source
        for node in individual_subgraph.nodes():
            individual_subgraph.nodes[node]['extracted_for'] = mol_name
            individual_subgraph.nodes[node]['extraction_method'] = 'reachability_from_combined'

        # ✅ ADD: Analyze node statistics for this extracted graph
        print(f"\n--- Analyzing Node Statistics for {mol_name} ---")
        print(f"NOTE: These molecules passed the filtering criteria:")
        if ea_cutoff is not None or mass_cutoff is not None:
            print(f"  Ea <= {ea_cutoff if ea_cutoff else 'N/A'} kcal/mol, Mass >= {mass_cutoff if mass_cutoff else 'N/A'} Da")
        try:
            stats, df = analyze_graph_node_statistics(individual_subgraph, verbose=verbose, return_dataframe=True)
            
            # Create directory for this molecule's statistics
            mol_stats_dir = graphs_dir / f"{mol_name}_{timestamp}"
            mol_stats_dir.mkdir(exist_ok=True)
            
            # Save statistics to CSV with metadata header
            stats_csv_path = mol_stats_dir / f"node_carbon_statistics_{mol_name}.csv"
            with open(stats_csv_path, 'w') as f:
                f.write(f"# Node Statistics for {mol_name} - Extracted from Filtered Combined Graph\n")
                f.write(f"# Ea cutoff: {ea_cutoff if ea_cutoff is not None else 'None'} kcal/mol\n")
                f.write(f"# Mass cutoff: {mass_cutoff if mass_cutoff is not None else 'None'} Da\n")
                f.write(f"# Total nodes in this extracted graph: {len(individual_subgraph.nodes())}\n")
                f.write(f"# Generated: {timestamp}\n")
                df.to_csv(f, index=False)
            print(f"✓ Node statistics saved to: {stats_csv_path}")
            
            # Save detailed molecule lists by carbon count
            molecules_by_carbon_path = mol_stats_dir / f"molecules_by_carbon_{mol_name}.csv"
            detailed_data = []
            for carbon_count, smiles_list in stats['molecules_by_carbon'].items():
                for smile in smiles_list:
                    formula = individual_subgraph.nodes[smile].get('molFormula', 'N/A')
                    iteration = individual_subgraph.nodes[smile].get('iteration', 'N/A')
                    detailed_data.append({
                        'Carbon_Count': carbon_count,
                        'SMILES': smile,
                        'Molecular_Formula': formula,
                        'Iteration': iteration
                    })
            
            if detailed_data:
                detailed_df = pd.DataFrame(detailed_data)
                
                # Write CSV with metadata header
                with open(molecules_by_carbon_path, 'w') as f:
                    f.write(f"# Detailed Molecule List for {mol_name} - Extracted from Filtered Combined Graph\n")
                    f.write(f"# Ea cutoff: {ea_cutoff if ea_cutoff is not None else 'None'} kcal/mol\n")
                    f.write(f"# Mass cutoff: {mass_cutoff if mass_cutoff is not None else 'None'} Da\n")
                    f.write(f"# Total molecules: {len(detailed_data)}\n")
                    f.write(f"# Generated: {timestamp}\n")
                    detailed_df.to_csv(f, index=False)
                
                print(f"✓ Detailed molecule list saved to: {molecules_by_carbon_path}")
            
        except Exception as e:
            print(f"⚠️  Warning: Could not generate node statistics for {mol_name}: {e}")
            if verbose:
                import traceback
                traceback.print_exc()

        # Export to pickle files
        savedFiles = export_graph_to_iteration_pickles(individual_subgraph, graphs_dir, mol_name=mol_name)
        
        # Save the extracted graph and get molecule data for comparison
        mol_dir, molecule_data = save_extracted_graph(individual_subgraph, mol_name, graphs_dir, timestamp)
        
        # Store the extracted graph and its data
        extracted_graphs[mol_name] = {
            'graph': individual_subgraph,
            'molecule_data': molecule_data
        }
        
        # Collect statistics
        num_nodes = len(individual_subgraph.nodes())
        num_edges = len(individual_subgraph.edges())
        
        # Count nodes by iteration
        iteration_counts = {}
        for node in individual_subgraph.nodes():
            iteration = individual_subgraph.nodes[node].get('iteration', 0)
            iteration_counts[iteration] = iteration_counts.get(iteration, 0) + 1
        
        # Store stats
        summary_stats.append({
            'molecule': mol_name,
            'roots': len(root_nodes),
            'total_nodes': num_nodes,
            'total_edges': num_edges,
            'pathways': num_edges,  # Each edge is a reaction pathway
            'iteration_distribution': iteration_counts
        })
    
    # Print summary table
    print("\n" + "="*80)
    print("EXTRACTED GRAPH STATISTICS")
    print("="*80)
    print(f"{'Molecule':<20} {'Roots':<8} {'Nodes':<10} {'Pathways':<10} {'Iterations'}")
    print("-"*80)
    
    for stats in summary_stats:
        iter_str = ', '.join([f"Iter{k}:{v}" for k, v in sorted(stats['iteration_distribution'].items())])
        print(f"{stats['molecule']:<20} {stats['roots']:<8} {stats['total_nodes']:<10} {stats['pathways']:<10} {iter_str}")
    
    print("="*80)
    print(f"Total graphs extracted: {len(extracted_graphs)}")
    print("="*80 + "\n")
    
    # Create combined comparison graph if we have multiple extracted graphs with data
    if len(extracted_graphs) > 1:
        # Prepare data for comparison (extract molecule_data from each graph)
        degree_centrality_data = {}
        in_degree_data = {}
        out_degree_data = {}
        
        for mol_name, graph_info in extracted_graphs.items():
            if isinstance(graph_info, dict) and 'molecule_data' in graph_info:
                mol_data = graph_info['molecule_data']
                if mol_data is not None and isinstance(mol_data, dict):
                    # Extract each type of data
                    if 'degree_centrality' in mol_data and mol_data['degree_centrality'] is not None:
                        degree_centrality_data[mol_name] = mol_data['degree_centrality']
                    if 'in_degree' in mol_data and mol_data['in_degree'] is not None:
                        in_degree_data[mol_name] = mol_data['in_degree']
                    if 'out_degree' in mol_data and mol_data['out_degree'] is not None:
                        out_degree_data[mol_name] = mol_data['out_degree']
        
        if len(degree_centrality_data) > 0 or len(in_degree_data) > 0 or len(out_degree_data) > 0:
            # Create comparison directory
            comparison_dir = graphs_dir / f"comparison_{timestamp}"
            comparison_dir.mkdir(exist_ok=True)
            
            # Create degree centrality comparison
            if len(degree_centrality_data) > 0:
                print("\nCreating combined degree centrality comparison graph...")
                create_combined_degree_centrality_comparison(degree_centrality_data, comparison_dir, top_n=5)
            
            # Create in-degree comparison
            if len(in_degree_data) > 0:
                print("\nCreating combined in-degree comparison graph...")
                create_in_degree_comparison(in_degree_data, comparison_dir, top_n=5)
            
            # Create out-degree comparison
            if len(out_degree_data) > 0:
                print("\nCreating combined out-degree comparison graph...")
                create_out_degree_comparison(out_degree_data, comparison_dir, top_n=5)
    
    # Return just the graphs (for backward compatibility)
    return_graphs = {}
    for mol_name, graph_info in extracted_graphs.items():
        if isinstance(graph_info, dict) and 'graph' in graph_info:
            return_graphs[mol_name] = graph_info['graph']
        else:
            return_graphs[mol_name] = graph_info
    
    return return_graphs
def get_all_reachable_nodes(graph, start_node, max_depth=None):
    """
    Find all nodes reachable from a starting node using BFS.
    """
    if start_node not in graph:
        return set()
    
    visited = set()
    queue = [(start_node, 0)]  # (node, depth)
    visited.add(start_node)
    
    while queue:
        current_node, depth = queue.pop(0)
        
        # Skip if max depth exceeded
        if max_depth is not None and depth >= max_depth:
            continue
        
        # Add all successors to queue
        if hasattr(graph, 'successors'):
            for successor in graph.successors(current_node):
                if successor not in visited:
                    visited.add(successor)
                    queue.append((successor, depth + 1))
    
    return visited

def analyze_extracted_graph(graph, mol_name):
    """Analyze the properties of an extracted individual graph"""
    print(f"\n--- Analysis for {mol_name} Extracted Graph ---")
    
    # Count nodes by iteration
    iteration_counts = {}
    source_counts = {}
    
    for node in graph.nodes():
        node_data = graph.nodes[node]
        
        # Count by iteration
        iteration = node_data.get('iteration', 0)
        if iteration not in iteration_counts:
            iteration_counts[iteration] = 0
        iteration_counts[iteration] += 1
        
        # Count by source (if available)
        source = node_data.get('source_name', 'unknown')
        if source not in source_counts:
            source_counts[source] = 0
        source_counts[source] += 1
    
    print("Nodes by iteration:")
    for iteration in sorted(iteration_counts.keys()):
        print(f"  Iteration {iteration}: {iteration_counts[iteration]} nodes")
    
    print("Nodes by source:")
    for source in sorted(source_counts.keys()):
        print(f"  {source}: {source_counts[source]} nodes")
    
    print(f"Total nodes: {len(graph.nodes())}")
    print(f"Total edges: {len(graph.edges())}")

def save_extracted_graph(graph, mol_name, graphs_dir, timestamp):
    """Save the extracted individual graph with proper naming"""
    
    # Create directory for this molecule
    mol_dir = graphs_dir / f"{mol_name}_extracted_{timestamp}"
    mol_dir.mkdir(exist_ok=True)
    
    # Save graph files
    graph_file = mol_dir / f"reaction_network_{mol_name}_extracted.graphml"
    gephi_file = mol_dir / f"reaction_network_{mol_name}_extracted.gexf"
    
    nx.write_graphml(graph, str(graph_file))
    nx.write_gexf(graph, str(gephi_file))
    
    print(f"Extracted graph for {mol_name} saved to {mol_dir}")
    
    # Generate analysis files
    centrality_dir = save_centrality_visualizations(graph, mol_dir, f"{mol_name}_extracted")
    laplacian_matrix = save_laplacian_matrix(graph, mol_dir, f"{mol_name}_extracted")
    
    # Create degree centrality connections bar graph
    print(f"\nGenerating degree centrality connections bar graph for {mol_name}...")
    molecule_data = create_degree_centrality_connections_bar_graph(graph, mol_dir, f"{mol_name}_extracted", top_n=5)
    
    # Create in-degree bar graph
    print(f"\nGenerating in-degree bar graph for {mol_name}...")
    in_degree_data = create_in_degree_bar_graph(graph, mol_dir, f"{mol_name}_extracted", top_n=5)
    
    # Create out-degree bar graph
    print(f"\nGenerating out-degree bar graph for {mol_name}...")
    out_degree_data = create_out_degree_bar_graph(graph, mol_dir, f"{mol_name}_extracted", top_n=5)
    
    # Create betweenness centrality bar graph
    print(f"\nGenerating betweenness centrality bar graph for {mol_name}...")
    betweenness_data = create_betweenness_centrality_bar_graph(graph, mol_dir, f"{mol_name}_extracted", top_n=5)
    
    return mol_dir, {
        'degree_centrality': molecule_data,
        'in_degree': in_degree_data,
        'out_degree': out_degree_data,
        'betweenness_centrality': betweenness_data
    }

def recalculate_iterations_relative_to_roots(subgraph, root_nodes, mol_name, verbose=False):
    """
    Recalculate iteration levels relative to the extracted graph's root nodes.
    Non-root nodes get iterations based on their distance from the roots.
    """
    # Preserve original iterations for reference
    for node in subgraph.nodes():
        subgraph.nodes[node]['original_combined_iteration'] = subgraph.nodes[node].get('iteration', 0)
    
    # Step 1: Set root nodes to iteration 0 (they should already be 0, but ensure it)
    new_iterations = {}
    for root_node in root_nodes:
        new_iterations[root_node] = 0
    
    # Step 2: BFS to assign iterations based on graph distance from roots
    queue = [(node, 0) for node in root_nodes]  # (node, current_iteration)
    visited = set(root_nodes)
    
    while queue:
        current_node, current_iteration = queue.pop(0)
        
        # Process all successors
        for successor in subgraph.successors(current_node):
            if successor not in visited:
                # New iteration = parent iteration + 1
                new_iteration = current_iteration + 1
                new_iterations[successor] = new_iteration
                
                queue.append((successor, new_iteration))
                visited.add(successor)
                
            elif successor in new_iterations:
                # Already visited - handle multiple paths
                existing_iteration = new_iterations[successor]
                proposed_iteration = current_iteration + 1
                
                # Take minimum iteration (shortest path from root)
                if proposed_iteration < existing_iteration:
                    new_iterations[successor] = proposed_iteration
                    # Re-queue to update its children
                    queue.append((successor, proposed_iteration))
    
    # Step 3: Apply new iterations to the graph
    changes_made = 0
    for node in subgraph.nodes():
        if node in new_iterations:
            old_iteration = subgraph.nodes[node].get('iteration')
            new_iteration = new_iterations[node]
            
            subgraph.nodes[node]['iteration'] = new_iteration
            
            if old_iteration != new_iteration:
                changes_made += 1
                if verbose:
                    print(f"    Updated: {node[:30]} from iter {old_iteration} → {new_iteration}")

def debug_cross_connections(combined_graph, root_molecules):
    """Debug function to check for cross-root connections"""
    print("\n=== DEBUG: Cross-Root Connections ===")
    
    # Find molecules that exist in multiple sources
    molecules_by_source = {}
    
    for node in combined_graph.nodes():
        node_data = combined_graph.nodes[node]
        source = node_data.get('source_name', 'Unknown')
        iteration = node_data.get('iteration', 0)
        
        if node not in molecules_by_source:
            molecules_by_source[node] = []
        molecules_by_source[node].append((source, iteration))
    
    # Find shared molecules
    shared_molecules = {smile: sources for smile, sources in molecules_by_source.items() 
                       if len(sources) > 1}
    
    print(f"Found {len(shared_molecules)} molecules shared between sources:")
    
    for smile, sources in list(shared_molecules.items())[:10]:  # Show first 10
        sources_str = ", ".join([f"{src}(iter{it})" for src, it in sources])
        print(f"  {smile[:50]}: {sources_str}")
        
        # Check if this molecule has connections to products
        if hasattr(combined_graph, 'successors'):
            successors = list(combined_graph.successors(smile))
            print(f"    → Has {len(successors)} products")
            
            if successors:
                # Check sources of successors
                successor_sources = set()
                for succ in successors[:3]:  # Check first 3
                    succ_source = combined_graph.nodes[succ].get('source_name', 'Unknown')
                    successor_sources.add(succ_source)
                print(f"    → Product sources: {successor_sources}")
    
    return shared_molecules

def check_specific_molecule_connections(combined_graph, target_smile):
    """Check connections for a specific molecule"""
    print(f"\n=== Checking connections for: {target_smile[:50]} ===")
    
    if target_smile not in combined_graph:
        print("Molecule not found in combined graph")
        return
    
    node_data = combined_graph.nodes[target_smile]
    print(f"Source: {node_data.get('source_name', 'Unknown')}")
    print(f"Iteration: {node_data.get('iteration', 'Unknown')}")
    
    # Check predecessors (parents)
    if hasattr(combined_graph, 'predecessors'):
        preds = list(combined_graph.predecessors(target_smile))
        print(f"Parents: {len(preds)}")
        for pred in preds:
            pred_source = combined_graph.nodes[pred].get('source_name', 'Unknown')
            pred_iter = combined_graph.nodes[pred].get('iteration', 'Unknown')
            print(f"  ← {pred[:30]} (source: {pred_source}, iter: {pred_iter})")
    
    # Check successors (products)
    if hasattr(combined_graph, 'successors'):
        succs = list(combined_graph.successors(target_smile))
        print(f"Products: {len(succs)}")
        for succ in succs:
            succ_source = combined_graph.nodes[succ].get('source_name', 'Unknown')
            succ_iter = combined_graph.nodes[succ].get('iteration', 'Unknown')
            print(f"  → {succ[:30]} (source: {succ_source}, iter: {succ_iter})")



