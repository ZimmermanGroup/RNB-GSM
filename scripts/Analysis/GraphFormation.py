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
from ExportGraphasPickle import export_graph_to_iteration_pickles,test_exported_pickle_files


def load_molecules_from_pickle(pickle_path: str, ea_cutoff: float = None, mass_cutoff: float = None) -> List[Any]:
    """
    Load molecule objects from a pickle file with optional filtering.
    Handles both single molecule and list of molecules stored in pickle file.
    
    Args:
        pickle_path (str): Path to the pickle file
        ea_cutoff (float, optional): Maximum Ea value to include (molecules with Ea <= cutoff)
        mass_cutoff (float, optional): Minimum molecular mass to include (molecules with mass >= cutoff)
        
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
        
        print(f"DEBUG: Loaded {len(data)} objects from pickle file")
        
        # ✅ FIX: Handle the data structure properly
        molecules = []
        for item in data:
            if isinstance(item, list):
                molecules.extend(item)  # Extend if it's a list of molecules
            elif isinstance(item, dict):
                molecules.extend(list(item.values()))  # Extend if it's a dict of molecules
            else:
                molecules.append(item)  # Append single molecule
        
        print(f"DEBUG: Extracted {len(molecules)} molecules total")
        print(f"Loaded {len(molecules)} molecules from {pickle_path}")
        
        # ✅ ALWAYS print basic stats before filtering
        if molecules:
            print(f"Sample molecule attributes:")
            sample_mol = molecules[0]
            attrs = [attr for attr in dir(sample_mol) if not attr.startswith('_')]
            print(f"  Available attributes: {attrs[:10]}...")  # Show first 10
            
            if hasattr(sample_mol, 'Ea'):
                print(f"  Sample Ea: {sample_mol.Ea}")
            if hasattr(sample_mol, 'smile'):
                print(f"  Sample SMILES: {sample_mol.smile}")
        
        # Apply filtering if cutoffs are specified
        if ea_cutoff is not None or mass_cutoff is not None:
            print(f"\n🔍 APPLYING FILTERS:")
            if ea_cutoff is not None:
                print(f"  Ea cutoff: <= {ea_cutoff} kcal/mol")
            if mass_cutoff is not None:
                print(f"  Mass cutoff: >= {mass_cutoff} Da")
                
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
                            print(f"Warning: Could not calculate mass for molecule {getattr(mol, 'smile', 'unknown')}")
                            mass_valid = False
                            mass_filtered_count += 1
                    except Exception as e:
                        print(f"Warning: Error calculating mass for molecule {i}: {e}")
                        mass_valid = False
                        mass_filtered_count += 1
                
                # Count molecules filtered by both criteria
                if not ea_valid and not mass_valid:
                    both_filtered_count += 1
                
                # Include molecule if it passes both filters
                if ea_valid and mass_valid:
                    filtered_molecules.append(mol)
            
            # ✅ ALWAYS print filtering statistics
            original_count = len(molecules)
            filtered_count = len(filtered_molecules)
            
            print(f"\n📊 FILTERING RESULTS:")
            print(f"  Before filtering: {original_count} molecules")
            print(f"  After filtering: {filtered_count} molecules")
            print(f"  Removed total: {original_count - filtered_count} molecules")
            
            if ea_cutoff is not None:
                print(f"  Removed by Ea filter (>{ea_cutoff}): {ea_filtered_count} molecules")
            if mass_cutoff is not None:
                print(f"  Removed by mass filter (<{mass_cutoff}): {mass_filtered_count} molecules")
            if ea_cutoff is not None and mass_cutoff is not None:
                print(f"  Removed by both filters: {both_filtered_count} molecules")
            
            molecules = filtered_molecules
        else:
            print("🔍 No filtering applied (cutoffs not specified)")
        
        # ✅ ALWAYS print summary of loaded molecules
        if molecules:
            print(f"\n📋 FINAL SUMMARY:")
            print(f"  Total molecules loaded: {len(molecules)}")
            print(f"  First molecule SMILES: {molecules[0].smile}")
            if len(molecules) > 1:
                print(f"  Last molecule SMILES: {molecules[-1].smile}")
            
            # Print statistics about the loaded molecules
            has_parents = sum(1 for mol in molecules if hasattr(mol, 'parents') and mol.parents)
            has_Ea = sum(1 for mol in molecules if hasattr(mol, 'Ea') and mol.Ea is not None)
            has_deltaE = sum(1 for mol in molecules if hasattr(mol, 'deltaE') and mol.deltaE is not None)
            
            print(f"  Statistics:")
            print(f"    Molecules with parents: {has_parents}")
            print(f"    Molecules with Ea: {has_Ea}")
            print(f"    Molecules with deltaE: {has_deltaE}")
            
            # Print Ea and mass statistics if available
            if has_Ea > 0:
                ea_values = [mol.Ea for mol in molecules if hasattr(mol, 'Ea') and mol.Ea is not None]
                if ea_values:
                    print(f"    Ea range: {min(ea_values):.2f} - {max(ea_values):.2f} kcal/mol")
            
            # Calculate mass statistics
            masses = []
            mass_calc_errors = 0
            for mol in molecules:
                try:
                    if hasattr(mol, 'molecule'):
                        rdkit_mol = mol.molecule
                    else:
                        rdkit_mol = Chem.MolFromSmiles(mol.smile)
                    
                    if rdkit_mol is not None:
                        mass = rdMolDescriptors.CalcExactMolWt(rdkit_mol)
                        masses.append(mass)
                    else:
                        mass_calc_errors += 1
                except:
                    mass_calc_errors += 1
                    continue
            
            if masses:
                print(f"    Mass range: {min(masses):.2f} - {max(masses):.2f} Da")
                print(f"    Mass calculation errors: {mass_calc_errors}")
            else:
                print(f"    Could not calculate masses for any molecules")
        else:
            print("⚠️  WARNING: No molecules found in file (or all filtered out)")
        
        return molecules
        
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
            
    if optimal_parent:
        print(f"Selected optimal parent for {pathway.smile}: {optimal_parent.smile} (Ea = {min_Ea if min_Ea != inf else 'None'})")
    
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
    print(f"\nProcessing root molecule file: {root_file}")
    root_molecules = load_molecules_from_pickle(root_file, ea_cutoff, mass_cutoff)
    for mol in root_molecules:
        pathway = MoleculePathway(mol, iteration=0)
        pathway.molFormula = get_unique_formula(mol, mol.smile)
        ordered_pathways.append(pathway)
        smile_pathways[mol.smile].append(pathway)
    
    # Process each iteration file in order
    for iter_num, iter_file in enumerate(iteration_files, 1):
        print(f"\nProcessing iteration {iter_num} file: {iter_file}")
        iter_molecules = load_molecules_from_pickle(iter_file, ea_cutoff, mass_cutoff)
        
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

def makeNetworkxGraph(ordered_pathways, smile_pathways, all_parent_connections):
    G = nx.DiGraph()
    
    # Group pathways by SMILES
    for smile, pathways in smile_pathways.items():
        if len(pathways) > 1:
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
    
    print(f"Created rich NetworkX graph with {len(G.nodes)} nodes and {len(G.edges)} edges")
    
    # Basic network analysis
    print("\nGraph Analysis:")
    print(f"Number of connected components: {nx.number_weakly_connected_components(G)}")
    print(f"Graph density: {nx.density(G):.4f}")
    
    # Create an undirected copy for some metrics
    G_undir = G.to_undirected() if not nx.is_directed(G) else G.to_undirected()
    
    # Get centrality measures if graph is not empty
    if len(G) > 0:
        try:
            # 1. Degree Centrality
            degree_centrality = nx.degree_centrality(G)
            most_central_degree = sorted(degree_centrality.items(), key=lambda x: x[1], reverse=True)[:5]
            print("\nMost central molecules (by degree centrality):")
            for molecule, centrality in most_central_degree:
                print(f"  {molecule}: {centrality:.4f} - Formula: {G.nodes[molecule]['molFormula']}")
            
            # Save degree centrality to nodes
            nx.set_node_attributes(G, degree_centrality, "degree_centrality")
        except Exception as e:
                print(f"Could not calculate degree centrality: {e}")
            
            # 2. Closeness Centrality (use undirected for disconnected graphs)
        try:
            closeness_centrality = nx.closeness_centrality(G_undir)
            most_central_closeness = sorted(closeness_centrality.items(), key=lambda x: x[1], reverse=True)[:5]
            print("\nMost central molecules (by closeness centrality):")
            for molecule, centrality in most_central_closeness:
                print(f"  {molecule}: {centrality:.4f} - Formula: {G.nodes[molecule]['molFormula']}")
            
            # Save closeness centrality to nodes
            nx.set_node_attributes(G, closeness_centrality, "closeness_centrality")
        except Exception as e:
            print(f"Could not calculate closeness centrality: {e}")
        
        # 3. Betweenness Centrality
        try:
            betweenness_centrality = nx.betweenness_centrality(G)
            most_central_betweenness = sorted(betweenness_centrality.items(), key=lambda x: x[1], reverse=True)[:5]
            print("\nMost central molecules (by betweenness centrality):")
            for molecule, centrality in most_central_betweenness:
                print(f"  {molecule}: {centrality:.4f} - Formula: {G.nodes[molecule]['molFormula']}")
            
            # Save betweenness centrality to nodes
            nx.set_node_attributes(G, betweenness_centrality, "betweenness_centrality")
        except Exception as e:
            print(f"Could not calculate betweenness centrality: {e}")
        
        # 4. Eigenvector Centrality
        try:
            eigenvector_centrality = nx.eigenvector_centrality_numpy(G_undir)
            most_central_eigenvector = sorted(eigenvector_centrality.items(), key=lambda x: x[1], reverse=True)[:5]
            print("\nMost central molecules (by eigenvector centrality):")
            for molecule, centrality in most_central_eigenvector:
                print(f"  {molecule}: {centrality:.4f} - Formula: {G.nodes[molecule]['molFormula']}")
            
            # Save eigenvector centrality to nodes
            nx.set_node_attributes(G, eigenvector_centrality, "eigenvector_centrality")
        except Exception as e:
            print(f"Could not calculate eigenvector centrality: {e}")
        
        # 5. Page Rank
        try:
            pagerank = nx.pagerank(G)
            most_central_pagerank = sorted(pagerank.items(), key=lambda x: x[1], reverse=True)[:5]
            print("\nMost central molecules (by PageRank):")
            for molecule, centrality in most_central_pagerank:
                print(f"  {molecule}: {centrality:.4f} - Formula: {G.nodes[molecule]['molFormula']}")
            
            # Save PageRank to nodes
            nx.set_node_attributes(G, pagerank, "pagerank")
        except Exception as e:
            print(f"Could not calculate PageRank: {e}")
        
    return G

def process_combined_graph(base_path, root_molecules, graphs_dir, timestamp, ea_cutoff=None, mass_cutoff=None):
    """Process all root molecules together to create a combined graph with proper iteration control."""
    print("Creating combined graph for all root molecules...")
    
    # Initialize empty lists to collect all molecules
    all_root_molecules = []
    # Group iteration files by their intended iteration level
    iteration_files_by_level = {1: [], 2: [], 3: []}
    
    # Combine all molecules from different root files
    for mol_data in root_molecules:
        print(f"Loading root molecule: {mol_data['name']}")
        
        # Load molecules from this root file with filtering
        root_file = mol_data["root_file"]
        root_mols = load_molecules_from_pickle(root_file, ea_cutoff, mass_cutoff)
        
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
    
    print(f"Combined {len(all_root_molecules)} root molecules from {len(root_molecules)} sources")
    print(f"Iteration files by level: {[(k, len(v)) for k, v in iteration_files_by_level.items()]}")
    
    # Process with controlled iteration assignment
    ordered_pathways, smile_pathways, all_parent_connections = process_iterations_with_controlled_iterations(
        str(combined_root_file), iteration_files_by_level, max_iterations=3, ea_cutoff=ea_cutoff, mass_cutoff=mass_cutoff
    )

    # Create the network graph
    nx_graph = makeNetworkxGraph(
        ordered_pathways, smile_pathways, all_parent_connections
    )

    # Validate iteration levels
    debug_iteration_levels(nx_graph, "combined")

    # Save graph to file formats
    combined_dir = graphs_dir / f"combined_{timestamp}"
    combined_dir.mkdir(exist_ok=True)

    print("\nPerforming cross-metric analysis for combined graph...")
    cross_metric_dir = analyze_cross_metric_centrality(nx_graph, combined_dir, "combined")
    print(f"Combined cross-metric analysis saved to {cross_metric_dir}")
    
    graph_file = combined_dir / f"reaction_network_combined.graphml"
    nx.write_graphml(nx_graph, str(graph_file))
    print(f"Combined graph saved to {graph_file}")
    
    # Save Gephi compatible format
    gephi_file = combined_dir / f"reaction_network_combined.gexf"
    nx.write_gexf(nx_graph, str(gephi_file))
    print(f"Combined graph saved in Gephi format to {gephi_file}")

    # Calculate and save Laplacian matrix
    laplacian_matrix = save_laplacian_matrix(nx_graph, combined_dir, "combined")
    
    # Save molecule images for centrality analysis
    print("\nGenerating centrality visualizations for combined graph...")
    centrality_dir = save_centrality_visualizations(nx_graph, combined_dir, "combined")
    print(f"Combined centrality visualizations saved to {centrality_dir}")

    # Clean up temporary file
    if combined_root_file.exists():
        os.remove(combined_root_file)
        
    return nx_graph

def process_iterations_with_controlled_iterations(root_file: str, iteration_files_by_level: dict, max_iterations: int = 3, ea_cutoff: float = None, mass_cutoff: float = None):
    """
    Process molecules with strict iteration level control and filtering.
    
    Args:
        root_file: Path to root molecules file
        iteration_files_by_level: Dict mapping iteration level to list of files
        max_iterations: Maximum iteration level allowed
        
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
    print(f"\nProcessing root molecule file: {root_file}")
    root_molecules = load_molecules_from_pickle(root_file, ea_cutoff, mass_cutoff)
    for mol in root_molecules:
        pathway = MoleculePathway(mol, iteration=0)
        pathway.molFormula = get_unique_formula(mol, mol.smile)
        ordered_pathways.append(pathway)
        smile_pathways[mol.smile].append(pathway)
    
    # Process each iteration level separately
    for iteration_level in range(1, max_iterations + 1):
        if iteration_level not in iteration_files_by_level:
            print(f"No files found for iteration level {iteration_level}")
            continue
            
        files_for_this_level = iteration_files_by_level[iteration_level]
        print(f"\nProcessing iteration level {iteration_level} with {len(files_for_this_level)} files")
        
        # Process all files for this iteration level
        for iter_file in files_for_this_level:
            print(f"  Processing file: {iter_file}")
            try:
                iter_molecules = load_molecules_from_pickle(iter_file, ea_cutoff, mass_cutoff)
                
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
    
    # Final validation
    print("\nFinal iteration validation:")
    iteration_counts = defaultdict(int)
    invalid_pathways = []
    
    for pathway in ordered_pathways:
        iteration_counts[pathway.iteration] += 1
        if pathway.iteration > max_iterations:
            invalid_pathways.append(pathway)
    
    for iteration in sorted(iteration_counts.keys()):
        status = "✓" if iteration <= max_iterations else "❌"
        print(f"  {status} Iteration {iteration}: {iteration_counts[iteration]} molecules")
    
    # Remove invalid pathways
    if invalid_pathways:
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
    
    print(f"\n✅ Final result: {len(ordered_pathways)} pathways with max iteration = {max([p.iteration for p in ordered_pathways])}")
    
    return ordered_pathways, smile_pathways, all_parent_connections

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
        print(f"Loading root molecule: {mol_data['name']}")
        
        # Load molecules from this root file
        root_file = mol_data["root_file"]
        root_mols = load_molecules_from_pickle(root_file)
        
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

def extract_individual_graphs_from_combined(combined_graph, root_molecules, graphs_dir, timestamp):
    print("\n=== Extracting Individual Graphs from Combined Graph ===")
    
    extracted_graphs = {}
    
    for mol_data in root_molecules:
        mol_name = mol_data["name"]
        print(f"\nExtracting subgraph for {mol_name}...")
        
        # Find root nodes for this molecule
        root_nodes = []
        for node in combined_graph.nodes():
            node_data = combined_graph.nodes[node]
            # ✅ FIX: Check both iteration and source_name correctly
            if (node_data.get('iteration', 0) == 0 and 
                node_data.get('source_name') == mol_name):  # ✅ Fixed check
                root_nodes.append(node)
        
        print(f"Found {len(root_nodes)} root nodes for {mol_name}")
        
        if not root_nodes:
            print(f"Warning: No root nodes found for {mol_name}")
            # ✅ Debug: Show what source names exist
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
            print(f"  From root {root_node[:50]}: {len(reachable_from_root)} reachable nodes")
        
        print(f"Total reachable nodes for {mol_name}: {len(reachable_nodes)}")
        
        # Extract subgraph containing only reachable nodes
        individual_subgraph = combined_graph.subgraph(reachable_nodes).copy()
        
        # ✅ ADD: Recalculate iterations relative to THIS graph's roots
        recalculate_iterations_relative_to_roots(individual_subgraph, root_nodes, mol_name)
        
        # Add metadata to track extraction source
        for node in individual_subgraph.nodes():
            individual_subgraph.nodes[node]['extracted_for'] = mol_name
            individual_subgraph.nodes[node]['extraction_method'] = 'reachability_from_combined'

        savedFiles= export_graph_to_iteration_pickles(individual_subgraph,graphs_dir,mol_name=mol_name)
        
        # Analyze the extracted graph
        analyze_extracted_graph(individual_subgraph, mol_name)
        
        # Save the extracted graph
        save_extracted_graph(individual_subgraph, mol_name, graphs_dir, timestamp)
        
        test_exported_pickle_files(savedFiles,mol_name=mol_name)
        extracted_graphs[mol_name] = individual_subgraph
    
    return extracted_graphs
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
    
    return mol_dir

def recalculate_iterations_relative_to_roots(subgraph, root_nodes, mol_name):
    """
    Recalculate iteration levels relative to the extracted graph's root nodes.
    Non-root nodes get iterations based on their distance from the roots.
    """
    print(f"  🔄 Recalculating iterations for {mol_name} (relative to its roots)...")
    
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
                print(f"    Updated: {node[:30]} from iter {old_iteration} → {new_iteration}")
    
    print(f"    ✅ Recalculated {changes_made} node iterations for {mol_name}")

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



