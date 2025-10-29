import os
import sys
from pathlib import Path
import pickle
import networkx as nx
import pandas as pd
from rdkit import Chem
from rdkit.Chem import Draw
from rdkit.Chem import AllChem
import matplotlib.pyplot as plt
from typing import Dict, List, Set, Tuple, Optional, Any
from atmospheric_reactions.rNetsVizSingleMol import MoleculePathway, visualize, create_compounds_csv,create_reactions_csv
from atmospheric_reactions.MoleculeClass import Molecule
from rnets import parser
import rnets
from rnets import parser
from rnets import plotter
from rnets.struct import Network, Compound, Reaction
from rnets.addons.colorbar import ColorbarCfg 
from rnets.chemistry import ChemCfg
from rnets.colors.colorschemes import PLASMA
from rnets.plotter.utils import GraphCfg, EdgeCfg, NodeCfg
import subprocess

def find_connected_molecules(graph_file: str, target_smile: str = None, 
                            target_formula: str = None, target_rank: int = None,
                            metric: str = None, depth: int = 1, 
                            output_dir: str = None) -> Dict:
    """
    Find connected molecules for a target molecule in the reaction network.
    
    Args:
        graph_file (str): Path to the NetworkX graph file (.graphml or .gexf)
        target_smile (str, optional): SMILES of the target molecule
        target_formula (str, optional): Molecular formula to search for
        target_rank (int, optional): Rank in a centrality measure to find target
        metric (str, optional): Centrality metric to use with rank (e.g., 'degree_centrality')
        depth (int): Connection depth to explore (default: 1)
        output_dir (str, optional): Directory to save visualizations
    
    Returns:
        Dict: Information about the connected molecules
    """
    # Load the graph
    if graph_file.endswith('.graphml'):
        G = nx.read_graphml(graph_file)
    elif graph_file.endswith('.gexf'):
        G = nx.read_gexf(graph_file)
    else:
        raise ValueError("Graph file must be .graphml or .gexf format")
    
    print(f"Loaded graph with {len(G.nodes)} nodes and {len(G.edges)} edges")
    
    # Find the target node
    target_node = None
    
    # Method 1: Direct SMILES match
    if target_smile and target_smile in G.nodes:
        target_node = target_smile
        print(f"Found target node by SMILES: {target_smile}")
    
    # Method 2: Formula match
    elif target_formula:
        matching_nodes = [node for node, attrs in G.nodes(data=True) 
                         if attrs.get('molFormula') == target_formula]
        
        if matching_nodes:
            if len(matching_nodes) > 1:
                print(f"Found multiple nodes ({len(matching_nodes)}) with formula {target_formula}:")
                for i, node in enumerate(matching_nodes):
                    print(f"  {i+1}: {node} - Iteration: {G.nodes[node].get('iteration')}")
                
                # Use the first match
                target_node = matching_nodes[0]
                print(f"Using first match: {target_node}")
            else:
                target_node = matching_nodes[0]
                print(f"Found target node by formula: {target_formula} -> {target_node}")
        else:
            print(f"No nodes found with formula {target_formula}")
            return {}
    
    # Method 3: Centrality rank
    elif target_rank is not None and metric:
        if metric not in G.nodes[list(G.nodes())[0]]:
            print(f"Error: Metric '{metric}' not found in graph")
            return {}
        
        # Get all nodes sorted by the specified metric
        nodes_by_metric = sorted(
            [(node, attrs.get(metric, 0)) for node, attrs in G.nodes(data=True)],
            key=lambda x: x[1], reverse=True
        )
        
        if target_rank <= len(nodes_by_metric):
            target_node = nodes_by_metric[target_rank - 1][0]  # Rank is 1-indexed
            print(f"Found target node by {metric} rank {target_rank}: {target_node}")
            print(f"  Formula: {G.nodes[target_node].get('molFormula')}")
            print(f"  {metric}: {nodes_by_metric[target_rank - 1][1]}")
        else:
            print(f"Rank {target_rank} is out of range (max rank: {len(nodes_by_metric)})")
            return {}
    
    if not target_node:
        print("No target node specified or found")
        return {}
    
    # Get target node attributes
    target_attrs = G.nodes[target_node]
    result = {
        "target": {
            "smile": target_node,
            "formula": target_attrs.get('molFormula', 'Unknown'),
            "iteration": target_attrs.get('iteration', 'Unknown'),
            "deltaE": target_attrs.get('deltaE', 'Unknown'),
            "Ea": target_attrs.get('Ea', 'Unknown'),
            "attributes": target_attrs
        },
        "connections": {}
    }
    targetMol= Molecule(molecule=Chem.MolFromSmiles(target_node))
                        #   Ea=target_attrs.get('Ea', None),
                        #   deltaE=target_attrs.get('deltaE', None))
    # targetMol=MoleculePathway(mol=targetMol,iteration=target_attrs.get('iteration', None))
    molecule_pathway = []
    # Get connected nodes at specified depth
    if depth == 1:
        # Get immediate neighbors
        predecessors = list(G.predecessors(target_node))
        successors = list(G.successors(target_node))
        
        # Store predecessor connections (reaction inputs)
        result["connections"]["predecessors"] = []
        for pred in predecessors:
            pred_attrs = G.nodes[pred]
            edge_attrs = G.edges[pred, target_node]
            
            result["connections"]["predecessors"].append({
                "smile": pred,
                "formula": pred_attrs.get('molFormula', 'Unknown'),
                "iteration": pred_attrs.get('iteration', 'Unknown'),
                # "deltaE": pred_attrs.get('deltaE', 'Unknown'),
                "relationship": edge_attrs.get('reaction_type', 'Unknown'),
                "edge_attributes": edge_attrs,
                "node_attributes": pred_attrs,
                "Ea": edge_attrs.get('Ea', 'Unknown'),
                "deltaE": edge_attrs.get('deltaE', 'Unknown')
            })
            predMol = Molecule(molecule=Chem.MolFromSmiles(pred),Ea=edge_attrs.get('Ea'),
                    deltaE=edge_attrs.get('deltaE'))
                #   Ea=None if edge_attrs.get('Ea', None) == 'N/A' else edge_attrs.get('Ea', None),
                #   deltaE=None if edge_attrs.get('deltaE', None) == 'N/A' else edge_attrs.get('deltaE', None))
                    
            predPathway=MoleculePathway(molecule=predMol,iteration=pred_attrs.get('iteration', None))
            predPathway.molFormula=pred_attrs.get('molFormula', 'Unknown')

            targetMol.appendParent(predMol)
            targetPathway=MoleculePathway(molecule=targetMol,iteration=target_attrs.get('iteration', None))
            targetPathway.molFormula=target_attrs.get('molFormula', 'Unknown')
            targetPathway.optimal_parent=predPathway
            molecule_pathway.append(targetPathway)


            molecule_pathway.append(predPathway)
        
        # Store successor connections (reaction products)
        result["connections"]["successors"] = []
        for succ in successors:
            succ_attrs = G.nodes[succ]
            edge_attrs = G.edges[target_node, succ]
            
            result["connections"]["successors"].append({
                "smile": succ,
                "formula": succ_attrs.get('molFormula', 'Unknown'),
                "iteration": succ_attrs.get('iteration', 'Unknown'),
                "deltaE": edge_attrs.get('deltaE', 'Unknown'),
                "relationship": edge_attrs.get('reaction_type', 'Unknown'),
                "edge_attributes": edge_attrs,
                "node_attributes": succ_attrs,
                "Ea": edge_attrs.get('Ea', 'Unknown'),
            })
            succMol= Molecule(molecule=Chem.MolFromSmiles(succ),
                          Ea=edge_attrs.get('Ea', None),
                          deltaE=edge_attrs.get('deltaE', None))
            succMol.appendParent(targetMol)
            succPathway=MoleculePathway(molecule=succMol,iteration=succ_attrs.get('iteration', None))
            succPathway.molFormula=succ_attrs.get('molFormula', 'Unknown')
            succPathway.optimal_parent=targetPathway
            molecule_pathway.append(succPathway)
    else:
        # For deeper exploration, use breadth-first search
        predecessors_by_depth = {}
        successors_by_depth = {}
        
        # Get predecessors by depth
        visited = {target_node}
        current_nodes = {target_node}
        for d in range(1, depth + 1):
            next_nodes = set()
            for node in current_nodes:
                for pred in G.predecessors(node):
                    if pred not in visited:
                        if d not in predecessors_by_depth:
                            predecessors_by_depth[d] = []
                        
                        pred_attrs = G.nodes[pred]
                        edge_attrs = G.edges[pred, node] if (pred, node) in G.edges else {}
                        
                        predecessors_by_depth[d].append({
                            "smile": pred,
                            "formula": pred_attrs.get('molFormula', 'Unknown'),
                            "iteration": pred_attrs.get('iteration', 'Unknown'),
                            "deltaE": pred_attrs.get('deltaE', 'Unknown'),
                            "relationship": edge_attrs.get('reaction_type', 'Unknown'),
                            "edge_attributes": edge_attrs,
                            "node_attributes": pred_attrs,
                            "connected_to": node
                        })
                        predMol= Molecule(molecule=Chem.MolFromSmiles(pred),
                          Ea=(pred_attrs.get('Ea', None)),
                          deltaE=pred_attrs.get('deltaE', None))


                        predPathway=MoleculePathway(molecule=predMol,iteration=pred_attrs.get('iteration', None))
                        predPathway.molFormula=pred_attrs.get('molFormula', 'Unknown')

                        targetMol.appendParent(predMol)
                        targetPathway=MoleculePathway(molecule=targetMol,iteration=target_attrs.get('iteration', None))
                        targetPathway.molFormula=target_attrs.get('molFormula', 'Unknown')
                        targetPathway.optimal_parent=predPathway
                        molecule_pathway.append(targetPathway)

                        molecule_pathway.append(predPathway)
                                                
                        next_nodes.add(pred)
                        visited.add(pred)
            
            current_nodes = next_nodes
        
        # Get successors by depth
        visited = {target_node}
        current_nodes = {target_node}
        for d in range(1, depth + 1):
            next_nodes = set()
            for node in current_nodes:
                for succ in G.successors(node):
                    if succ not in visited:
                        if d not in successors_by_depth:
                            successors_by_depth[d] = []
                        
                        succ_attrs = G.nodes[succ]
                        edge_attrs = G.edges[node, succ] if (node, succ) in G.edges else {}
                        
                        successors_by_depth[d].append({
                            "smile": succ,
                            "formula": succ_attrs.get('molFormula', 'Unknown'),
                            "iteration": succ_attrs.get('iteration', 'Unknown'),
                            "deltaE": succ_attrs.get('deltaE', 'Unknown'),
                            "relationship": edge_attrs.get('reaction_type', 'Unknown'),
                            "edge_attributes": edge_attrs,
                            "node_attributes": succ_attrs,
                            "connected_to": node
                        })
                        succMol= Molecule(molecule=Chem.MolFromSmiles(succ),
                          Ea=succ_attrs.get('Ea', None),
                          deltaE=succ_attrs.get('deltaE', None))
                        succMol.appendParent(targetMol)
                        succPathway=MoleculePathway(molecule=succMol,iteration=succ_attrs.get('iteration', None))
                        succPathway.molFormula=succ_attrs.get('molFormula', 'Unknown')
                        succPathway.optimal_parent=targetPathway
                        molecule_pathway.append(succPathway)

                        next_nodes.add(succ)
                        visited.add(succ)
            
            current_nodes = next_nodes
        
        result["connections"]["predecessors_by_depth"] = predecessors_by_depth
        result["connections"]["successors_by_depth"] = successors_by_depth
        
        # Add counts for easy reference
        result["counts"] = {
            "predecessors": sum(len(nodes) for nodes in predecessors_by_depth.values()),
            "successors": sum(len(nodes) for nodes in successors_by_depth.values()),
            "total": sum(len(nodes) for nodes in predecessors_by_depth.values()) + 
                    sum(len(nodes) for nodes in successors_by_depth.values())
        }
    # Create visualizations if output directory is provided
    if output_dir:
        # Create base output directory
        base_output_path = Path(output_dir)
        base_output_path.mkdir(parents=True, exist_ok=True)
        
        # Create a subfolder with the molecule's formula
        mol_formula = result['target']['formula'].replace('/', '_').replace('\\', '_')
        output_path = base_output_path / mol_formula
        output_path.mkdir(parents=True, exist_ok=True)
        
        print(f"Saving all outputs to subfolder: {output_path}")

        graphPath= output_path / "rNetgraph"
        graphPath.mkdir(parents=True, exist_ok=True)

        assets_dir = graphPath / "assets"
        assets_dir.mkdir(exist_ok=True)
        compounds_file = assets_dir / "compounds.csv"
        reactions_file = assets_dir / "reactions.csv"

        create_compounds_csv(molecule_pathway, output_file=str(assets_dir/ "compounds.csv"), key='Struct')
        create_reactions_csv(molecule_pathway, output_file=str(assets_dir/ "reactions.csv"), key='Struct')
        # try:
        #     visualize(str(assets_dir/ "compounds.csv"), str(assets_dir/ "reactions.csv"), keywords='MolStruct', output_prefix=str(graphPath / "Graph"))
        # except Exception as e:
        #     print(f"Error creating visualizations: {e}")

        try:
        # Create a network from the CSV files
            network = parser.parse_network_from_file(
            compounds_file,
            reactions_file
            )
            print(f"Successfully parsed network with {len(network.compounds)} compounds "
                  f"and {len(network.reactions)} reactions")
        except Exception as e:
            print(f"Error creating network: {str(e)}", file=sys.stderr) 
            raise
        
        colorbar_cfg = ColorbarCfg(width=2)
        chem_cfg = ChemCfg(e_units='kcal/mol')
        node_cfg=NodeCfg(opts={'size':'50','labelloc':'b','fontsize':'20'})
        edge_cfg=EdgeCfg(width=3,opts={'fontsize':'30'})
        graph_cfg = GraphCfg(colorscheme=PLASMA,opts={'size':'100','ratio':'0.4','newrank':'true','pack':'true'},
                             edge=edge_cfg,node=node_cfg)
        
        graph=plotter.thermo.build_dotgraph(network,colorbar_cfg=colorbar_cfg,
                                            chem_cfg=chem_cfg,graph_cfg=graph_cfg)
        
        # Use os.path.join to create paths properly
        dot_file = graphPath / f"{mol_formula}.dot"
        with open(dot_file, 'w', encoding="utf8") as of:
            of.write(str(graph))

        # Generating a PNG from the created .dot file
        png_file = graphPath / f"{mol_formula}.png"
        subprocess.run(f'dot -Tpng {dot_file} -o {png_file}', shell=True)




        # Create CSV files with connection information
        if depth == 1:
            # Create predecessor CSV
            if result["connections"]["predecessors"]:
                pred_df = pd.DataFrame(result["connections"]["predecessors"])
                pred_csv = output_path / f"predecessors.csv"
                pred_df.to_csv(pred_csv, index=False)
                print(f"Saved predecessor data to {pred_csv}")
            
            # Create successor CSV
            if result["connections"]["successors"]:
                succ_df = pd.DataFrame(result["connections"]["successors"])
                succ_csv = output_path / f"successors.csv"
                succ_df.to_csv(succ_csv, index=False)
                print(f"Saved successor data to {succ_csv}")
            
        else:
            # Create depth-based CSVs
            for depth_level, preds in result["connections"]["predecessors_by_depth"].items():
                if preds:
                    pred_df = pd.DataFrame(preds)
                    pred_csv = output_path / f"predecessors_depth{depth_level}.csv"
                    pred_df.to_csv(pred_csv, index=False)
                    print(f"Saved depth {depth_level} predecessor data to {pred_csv}")
            
            for depth_level, succs in result["connections"]["successors_by_depth"].items():
                if succs:
                    succ_df = pd.DataFrame(succs)
                    succ_csv = output_path / f"successors_depth{depth_level}.csv"
                    succ_df.to_csv(succ_csv, index=False)
                    print(f"Saved depth {depth_level} successor data to {succ_csv}")
        
        # Create molecule visualizations
        try:
            # Visualize target molecule
            target_mol = Chem.MolFromSmiles(target_node)
            if target_mol:
                # Generate 2D coordinates
                AllChem.Compute2DCoords(target_mol)
                
                # Save target molecule image
                target_img = Draw.MolToImage(
                    target_mol, 
                    size=(400, 400),
                    legend=f"Target: {result['target']['formula']}"
                )
                target_img_path = output_path / f"target.png"
                target_img.save(str(target_img_path))
                print(f"Saved target molecule image to {target_img_path}")
                
                # Visualize connected molecules
                if depth == 1:
                    # Create grid for predecessors
                    if result["connections"]["predecessors"]:
                        try:
                            pred_mols = []
                            pred_legends = []
                            
                            for pred in result["connections"]["predecessors"]:
                                mol = Chem.MolFromSmiles(pred["smile"])
                                if mol:
                                    AllChem.Compute2DCoords(mol)
                                    pred_mols.append(mol)
                                    pred_legends.append(f"{pred['formula']}\n{pred['relationship']}")
                            
                            if pred_mols:
                                img = Draw.MolsToGridImage(
                                    pred_mols,
                                    molsPerRow=min(3, len(pred_mols)),
                                    subImgSize=(300, 300),
                                    legends=pred_legends
                                )
                                img_path = output_path / f"predecessors.png"
                                img.save(str(img_path))
                                print(f"Saved predecessor molecules image to {img_path}")
                        except Exception as e:
                            print(f"Error creating predecessor visualization: {e}")
                    
                    # Create grid for successors
                    if result["connections"]["successors"]:
                        try:
                            succ_mols = []
                            succ_legends = []
                            
                            for succ in result["connections"]["successors"]:
                                mol = Chem.MolFromSmiles(succ["smile"])
                                if mol:
                                    AllChem.Compute2DCoords(mol)
                                    succ_mols.append(mol)
                                    succ_legends.append(f"{succ['formula']}\n{succ['relationship']}")
                            
                            if succ_mols:
                                img = Draw.MolsToGridImage(
                                    succ_mols,
                                    molsPerRow=min(3, len(succ_mols)),
                                    subImgSize=(300, 300),
                                    legends=succ_legends
                                )
                                img_path = output_path / f"successors.png"
                                img.save(str(img_path))
                                print(f"Saved successor molecules image to {img_path}")
                        except Exception as e:
                            print(f"Error creating successor visualization: {e}")
                
                # Create a subgraph visualization
                # create_subgraph_visualization(G, target_node, output_path, depth)
                
        except Exception as e:
            print(f"Error creating molecule visualizations: {e}")
    
    print(f"\nTarget molecule: {result['target']['formula']} ({target_node})")
    print(f"Total connected molecules: {len(result['connections'].get('predecessors', [])) + len(result['connections'].get('successors', []))}")
    
    return result


def analyze_top_molecules(graph_file, output_base_dir, metrics=None, top_n=5, depth=1):
    """
    Analyze the top molecules by various centrality measures.
    
    Args:
        graph_file: Path to the NetworkX graph file
        output_base_dir: Base directory for outputs
        metrics: List of centrality metrics to analyze (default: all available metrics)
        top_n: Number of top molecules to analyze for each metric
        depth: Depth of connections to explore
    """
    if metrics is None:
        metrics = ['degree_centrality', 'betweenness_centrality', 
                   'closeness_centrality', 'eigenvector_centrality', 'pagerank']
    
    # Create the base output directory
    base_dir = Path(output_base_dir)
    base_dir.mkdir(exist_ok=True)
    
    # Load the graph once to get available metrics
    if graph_file.endswith('.graphml'):
        G = nx.read_graphml(graph_file)
    elif graph_file.endswith('.gexf'):
        G = nx.read_gexf(graph_file)
    else:
        raise ValueError("Graph file must be .graphml or .gexf format")
    
    # Check which metrics are available in the graph
    test_node = list(G.nodes())[0]  # Get the first node
    available_metrics = [m for m in metrics if m in G.nodes[test_node]]
    
    if not available_metrics:
        print(f"Error: None of the requested metrics {metrics} are available in the graph")
        print(f"Available attributes: {list(G.nodes[test_node].keys())}")
        return
    
    print(f"Analyzing top molecules by: {available_metrics}")
    
    # For each available metric, analyze the top N molecules
    for metric in available_metrics:
        print(f"\n{'='*50}\nAnalyzing top molecules by {metric}\n{'='*50}")
        metric_dir = base_dir / f"top_{metric}"
        metric_dir.mkdir(exist_ok=True)
        
        # Analyze each of the top N molecules
        for rank in range(1, top_n + 1):
            print(f"\n--- Analyzing rank {rank} by {metric} ---")
            
            # Create output directory for this specific molecule
            molecule_dir = metric_dir / f"rank_{rank}"
            molecule_dir.mkdir(exist_ok=True)
            
            # Find connected molecules
            result = find_connected_molecules(
                graph_file=graph_file,
                target_rank=rank,
                metric=metric,
                depth=depth,
                output_dir=str(molecule_dir)
            )
            
            print(f"Completed analysis for rank {rank} by {metric}")
            
    print("\nAnalysis complete!")

# Example of direct function calls:

baseDir="/home/paraspb/Atmospheric/Alkane_Oxidation_Process/Automated_Data/Graph_analysis/Alkane-combination/iso-n-pentane/OH-Graphs/Results/n-Pentane_extracted_20250829_125926/"
output_dir = os.path.join(baseDir, "molecule_analysis/specific_molecule")
# 1. Analyze a specific molecule by SMILES string
find_connected_molecules(
    graph_file="/home/paraspb/Atmospheric/Alkane_Oxidation_Process/Automated_Data/Graph_analysis/Alkane-combination/iso-n-pentane/Cl-graphs/Results/n-Pentane_extracted_20250829_123804/reaction_network_n-Pentane_extracted.graphml",
    target_smile="[H]C(=O)C(=O)C([H])([H])C([H])([H])[H]",
    depth=1,
    output_dir=output_dir
)

# 2. Analyze a molecule by formula
# find_connected_molecules(
#     graph_file="/home/paraspb/Atmospheric/Alkane_Oxidation_Process/Automated_Data/Graph_analysis/Alkane-combination/pentanes-hexanes/Analysis/Results/combined_20250606_114533/reaction_network_combined.graphml",
#     target_formula="C4H4O3_2",
#     depth=1,
#     output_dir=output_dir
# )

# # 3. Analyze the most central molecule by degree centrality
# find_connected_molecules(
#     graph_file="/home/paraspb/Atmospheric/Atmospheric-Reactions/codes/Visualization/networkx/graphs/reaction_network_20250521_100128.graphml",
#     target_rank=1,
#     metric="degree_centrality",
#     depth=2,
#     output_dir="./molecule_analysis/most_central"
# )

# # 4. Run the comprehensive analysis on top molecules
# analyze_top_molecules(
#     graph_file="/home/paraspb/Atmospheric/Atmospheric-Reactions/codes/Visualization/networkx/graphs/reaction_network_20250521_100128.graphml",
#     output_base_dir="./molecule_analysis",
#     metrics=["degree_centrality", "betweenness_centrality"],
#     top_n=3,
#     depth=1
# )