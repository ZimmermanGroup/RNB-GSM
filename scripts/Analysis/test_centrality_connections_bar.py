#!/usr/bin/env python3
"""
Test script to generate degree centrality connections bar graphs from existing graph files.
Edit the configuration section below to specify your graph files and output directory.

USAGE:
    1. Edit the CONFIGURATION section below
    2. Run: python test_centrality_connections_bar.py
    
EXAMPLES:
    # For a single graph:
    SINGLE_GRAPH_FILE = "Results/isopentane_extracted_20251030/reaction_network_isopentane_extracted.graphml"
    GRAPH_FILES = []
    
    # For multiple graphs (comparison):
    SINGLE_GRAPH_FILE = None
    GRAPH_FILES = [
        "Results/isopentane_extracted_20251030/reaction_network_isopentane_extracted.graphml",
        "Results/n-Pentane_extracted_20251030/reaction_network_n-Pentane_extracted.graphml",
    ]
    
    # Node removal analysis with custom nodes:
    PERFORM_NODE_REMOVAL_ANALYSIS = True
    CUSTOM_NODES_TO_REMOVE = ['C=O', 'CC=O', 'C5H12']  # Formaldehyde, acetaldehyde, pentane
    # Or use SMILES strings:
    # CUSTOM_NODES_TO_REMOVE = ['C=O', 'CC(=O)', 'CCCCC']
"""

import networkx as nx
from pathlib import Path
from Graph_analysis_Viz import (create_degree_centrality_connections_bar_graph, create_combined_degree_centrality_comparison,
                                 create_in_degree_bar_graph, create_out_degree_bar_graph,
                                 create_in_degree_comparison, create_out_degree_comparison,
                                 create_degree_centrality_molecule_grid, create_in_degree_molecule_grid, 
                                 create_out_degree_molecule_grid,
                                 create_betweenness_centrality_bar_graph, create_combined_betweenness_centrality_comparison,
                                 create_betweenness_centrality_molecule_grid, create_persistence_analysis,
                                 create_combined_centrality_molecule_grid)
from molecule_renderer import generate_molecule_image as _generate_std_molecule_image


# ============================================================================
# CONFIGURATION - EDIT THESE PATHS
# ============================================================================

# Option 1: Single graph mode
# Uncomment and edit the path below for single graph visualization
SINGLE_GRAPH_FILE = None #"/Users/paras/Desktop/Atmospheric Project/Repository/Analysis/iso-n-pentane/Cl-graph/Results/n-Pentane_extracted_20251104_184103/reaction_network_n-Pentane_extracted.graphml"
# SINGLE_GRAPH_FILE = "Results/isopentane_extracted_20251030_184906/reaction_network_isopentane_extracted.graphml"

# Option 2: Multiple graphs mode (creates individual + comparison graphs)
# Uncomment and edit the paths below for multiple graph comparison
GRAPH_FILES = [
    # "/Users/paras/Desktop/Atmospheric Project/Repository/Analysis/CCSD(t)/Cl-graph/Results/n-Pentane_extracted_1/reaction_network_n-Pentane_extracted.graphml",
    # "/Users/paras/Desktop/Atmospheric Project/Repository/Analysis/CCSD(t)/Cl-graph/Results/isopentane_extracted_1/reaction_network_isopentane_extracted.graphml",
    "//Users/paras/Desktop/Atmospheric Project/Repository/Analysis/CCSD(t)/OH-graph/Results/n-Pentane_extracted_1/reaction_network_n-Pentane_extracted.graphml",
    "/Users/paras/Desktop/Atmospheric Project/Repository/Analysis/CCSD(t)/OH-graph/Results/isopentane_extracted_1/reaction_network_isopentane_extracted.graphml"
]

# Output directory (where to save the visualizations)
# If None, saves to the same directory as the graph file(s)
OUTPUT_DIR = "/Users/paras/Desktop/Atmospheric Project/Repository/Analysis/CCSD(t)/Centrality-Analysis/OH-centrality/"
# OUTPUT_DIR = "Results/custom_visualization_output"

# Number of top molecules to display in bar graphs
TOP_N = 5

# Analysis types to perform (set to True/False)
ANALYZE_DEGREE_CENTRALITY = False
ANALYZE_IN_DEGREE = False
ANALYZE_OUT_DEGREE = True
ANALYZE_BETWEENNESS_CENTRALITY = True

# Node removal analysis configuration
PERFORM_NODE_REMOVAL_ANALYSIS = False  # Set to True to enable
NODE_REMOVAL_TOP_N = 1  # Number of top nodes to remove (ignored if using custom nodes)
NODE_REMOVAL_METRICS = ['betweenness_centrality']  # Which metrics to use (ignored if using custom nodes)

# Custom node removal - specify exact nodes to remove (by SMILES or molecular formula)
# Leave as None to use automatic selection based on NODE_REMOVAL_METRICS
# Example: ['CC(C)CC', 'CCCCC', 'C=O']  # SMILES strings
# Example: ['C5H12', 'CH2O']  # Molecular formulas
CUSTOM_NODES_TO_REMOVE = None #['[H]OC([H])([H])C([H])([H])C([H])([H])C([H])=O','[H]OC([H])(C([H])([H])[H])C([H])([H])C([H])([H])C([H])=O','[H]C(=O)C([H])([H])C([H])([H])C([H])([H])C([H])([H])[H]',
                         #'[H]OC([H])([H])C([H])(C([H])([H])[H])C([H])([H])C([H])=O','[H]OC([H])([H])C([H])([H])C([H])(C([H])=O)C([H])([H])[H]']

# ============================================================================
# END CONFIGURATION
# ============================================================================

def _visualize_orphaned_nodes(orphaned_details, output_dir, graph_name):
    """
    Create a visualization showing orphaned/unreachable nodes after removal with RDKit molecular structures.
    
    Args:
        orphaned_details: List of (smile, formula) tuples for orphaned nodes
        output_dir: Directory to save the image
        graph_name: Name of the graph for labeling
    """
    import matplotlib.pyplot as plt
    from matplotlib.patches import Rectangle
    from matplotlib.offsetbox import OffsetImage, AnnotationBbox
    from rdkit import Chem
    from rdkit.Chem import Draw
    from io import BytesIO
    from PIL import Image
    import numpy as np
    
    if not orphaned_details:
        return
    
    # Create figure with space for molecular structures
    n_molecules = len(orphaned_details)
    fig_height = max(8, n_molecules * 1.2)
    fig, ax = plt.subplots(figsize=(14, fig_height))
    ax.axis('off')
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    
    # Title
    title = f"Orphaned/Unreachable Nodes After Removal\n{graph_name}"
    fig.suptitle(title, fontsize=18, fontweight='bold', y=0.98)
    
    # Add explanation text
    explanation = (
        f"These {n_molecules} molecules became disconnected from the main reaction network.\n"
        "They are either isolated or in small fragments that cannot be reached from the primary oxidation pathway."
    )
    ax.text(0.5, 0.95, explanation, ha='center', va='top', fontsize=12, 
            transform=ax.transAxes, style='italic', wrap=True,
            bbox=dict(boxstyle='round', facecolor='wheat', alpha=0.3))
    
    # Calculate layout
    y_start = 0.88
    y_spacing = 0.78 / n_molecules
    mol_img_size = min(0.08, y_spacing * 0.8)  # Adjust based on spacing
    
    # Header
    ax.text(0.05, y_start, "Structure", fontsize=14, fontweight='bold', transform=ax.transAxes)
    ax.text(0.20, y_start, "Formula", fontsize=14, fontweight='bold', transform=ax.transAxes)
    ax.text(0.35, y_start, "SMILES", fontsize=14, fontweight='bold', transform=ax.transAxes)
    
    # Draw header underline
    ax.plot([0.03, 0.97], [y_start - 0.015, y_start - 0.015], 'k-', lw=2, transform=ax.transAxes)
    
    # Generate molecular structures and list each orphaned node
    for i, (smile, formula) in enumerate(orphaned_details):
        y_pos = y_start - (i + 1) * y_spacing
        
        # Alternate background colors
        if i % 2 == 0:
            rect = Rectangle((0.02, y_pos - y_spacing/2 + 0.005), 0.96, y_spacing - 0.01,
                           transform=ax.transAxes, facecolor='lightgray', alpha=0.3, zorder=0)
            ax.add_patch(rect)
        
        # Generate molecular structure image using molecule_renderer
        try:
            # Create temporary path for molecule image
            temp_img_dir = Path(output_dir) / "temp_molecule_images"
            temp_img_dir.mkdir(parents=True, exist_ok=True)
            temp_img_path = temp_img_dir / f"mol_{i}.svg"
            
            # Generate molecule image using standardized renderer
            result = _generate_std_molecule_image(smile, temp_img_path)
            
            if result:
                transparent_path, white_path = result
                
                # Load the white background SVG and convert to image
                from cairosvg import svg2png
                from PIL import Image
                from io import BytesIO
                
                # Convert SVG to PNG in memory
                png_data = svg2png(url=white_path, output_width=300, output_height=300)
                img = Image.open(BytesIO(png_data))
                
                # Convert PIL image to numpy array
                img_array = np.array(img)
                
                # Create OffsetImage and add to plot
                imagebox = OffsetImage(img_array, zoom=mol_img_size * fig_height / 2)
                imagebox.image.axes = ax
                
                ab = AnnotationBbox(imagebox, (0.11, y_pos), 
                                  frameon=False, 
                                  xycoords='axes fraction',
                                  box_alignment=(0.5, 0.5))
                ax.add_artist(ab)
            else:
                # If molecule can't be generated, show placeholder
                ax.text(0.11, y_pos, "N/A", fontsize=10, ha='center', va='center',
                       transform=ax.transAxes, style='italic', color='gray')
        except ImportError:
            # Fallback to RDKit if cairosvg not available
            try:
                from rdkit import Chem
                from rdkit.Chem import Draw, AllChem
                mol = Chem.MolFromSmiles(smile)
                if mol is not None:
                    AllChem.Compute2DCoords(mol)
                    img_size = 300
                    img = Draw.MolToImage(mol, size=(img_size, img_size), kekulize=True, 
                                         wedgeBonds=True, fitImage=True)
                    img_array = np.array(img)
                    imagebox = OffsetImage(img_array, zoom=mol_img_size * fig_height / 2)
                    imagebox.image.axes = ax
                    ab = AnnotationBbox(imagebox, (0.11, y_pos), 
                                      frameon=False, 
                                      xycoords='axes fraction',
                                      box_alignment=(0.5, 0.5))
                    ax.add_artist(ab)
                else:
                    ax.text(0.11, y_pos, "N/A", fontsize=10, ha='center', va='center',
                           transform=ax.transAxes, style='italic', color='gray')
            except Exception as e:
                ax.text(0.11, y_pos, "Error", fontsize=10, ha='center', va='center',
                       transform=ax.transAxes, style='italic', color='red')
                print(f"  ⚠️  Could not generate structure for {formula}: {str(e)}")
        except Exception as e:
            # Error handling - show placeholder
            ax.text(0.11, y_pos, "Error", fontsize=10, ha='center', va='center',
                   transform=ax.transAxes, style='italic', color='red')
            print(f"  ⚠️  Could not generate structure for {formula}: {str(e)}")
        
        # Formula
        ax.text(0.20, y_pos, formula, fontsize=12, fontweight='bold', 
                transform=ax.transAxes, verticalalignment='center')
        
        # SMILES (truncated if too long)
        smiles_display = smile if len(smile) <= 60 else smile[:57] + "..."
        ax.text(0.35, y_pos, smiles_display, fontsize=9, family='monospace',
                transform=ax.transAxes, verticalalignment='center')
    
    # Add footer with count
    ax.text(0.5, 0.03, f"Total orphaned molecules: {n_molecules}", 
            ha='center', fontsize=12, fontweight='bold', transform=ax.transAxes,
            bbox=dict(boxstyle='round', facecolor='lightcoral', alpha=0.5))
    
    # Save figure
    output_path = Path(output_dir)
    output_path.mkdir(parents=True, exist_ok=True)
    output_file = output_path / f"orphaned_nodes_{graph_name}.png"
    
    plt.tight_layout()
    plt.savefig(output_file, dpi=300, bbox_inches='tight')
    plt.close()
    
    # Clean up temporary molecule images
    temp_img_dir = Path(output_dir) / "temp_molecule_images"
    if temp_img_dir.exists():
        import shutil
        shutil.rmtree(temp_img_dir)
    
    print(f"\n📊 Orphaned nodes visualization saved to: {output_file}")

def analyze_graph_robustness(G, output_dir, graph_name, top_n=3, metrics=None, custom_nodes=None):
    """
    Analyze how the graph changes when key nodes are removed.
    
    This performs "node removal analysis" to understand network robustness:
    - Removes specified nodes (custom) OR top N nodes based on centrality metrics
    - Compares original vs. modified graph statistics
    - Identifies critical nodes whose removal significantly impacts the network
    
    Args:
        G (nx.DiGraph): The graph to analyze
        output_dir (Path): Directory to save analysis results
        graph_name (str): Name of the graph for labeling
        top_n (int): Number of top nodes to remove (default: 3, ignored if custom_nodes is provided)
        metrics (list): List of centrality metrics to test. Options:
                       ['betweenness_centrality', 'degree_centrality', 'in_degree', 'out_degree']
                       Default: ['betweenness_centrality', 'degree_centrality']
                       Ignored if custom_nodes is provided.
        custom_nodes (list): List of specific nodes to remove (by SMILES or molecular formula)
                            If provided, overrides top_n and metrics parameters.
                            Example: ['CC(C)CC', 'CCCCC'] or ['C5H12', 'CH2O']
    
    Returns:
        dict: Dictionary containing analysis results
    """
    if metrics is None and custom_nodes is None:
        metrics = ['betweenness_centrality', 'degree_centrality']
    
    print(f"\n{'='*80}")
    print(f"NODE REMOVAL ANALYSIS: {graph_name}")
    if custom_nodes is not None:
        print(f"Testing network robustness by removing custom nodes")
    else:
        print(f"Testing network robustness by removing top {top_n} nodes")
    print('='*80)
    
    # Calculate original graph statistics
    original_stats = {
        'nodes': G.number_of_nodes(),
        'edges': G.number_of_edges(),
        'density': nx.density(G),
        'avg_degree': sum(dict(G.degree()).values()) / G.number_of_nodes() if G.number_of_nodes() > 0 else 0,
    }
    
    # Try to calculate additional metrics (may fail for disconnected graphs)
    try:
        original_stats['avg_shortest_path'] = nx.average_shortest_path_length(G)
    except:
        original_stats['avg_shortest_path'] = 'N/A (disconnected)'
    
    try:
        # For directed graphs, use weak connectivity
        largest_cc = max(nx.weakly_connected_components(G), key=len)
        original_stats['largest_component_size'] = len(largest_cc)
        original_stats['largest_component_fraction'] = len(largest_cc) / G.number_of_nodes()
    except:
        original_stats['largest_component_size'] = G.number_of_nodes()
        original_stats['largest_component_fraction'] = 1.0
    
    print(f"\nOriginal Graph Statistics:")
    print(f"  Nodes: {original_stats['nodes']}")
    print(f"  Edges: {original_stats['edges']}")
    print(f"  Density: {original_stats['density']:.4f}")
    print(f"  Average Degree: {original_stats['avg_degree']:.2f}")
    print(f"  Average Shortest Path: {original_stats['avg_shortest_path']}")
    print(f"  Largest Component: {original_stats['largest_component_size']} nodes ({original_stats['largest_component_fraction']:.1%})")
    
    results = {
        'original': original_stats,
        'removal_tests': {}
    }
    
    # Handle custom nodes removal
    if custom_nodes is not None:
        print(f"\n{'='*80}")
        print(f"Testing removal of custom nodes")
        print('='*80)
        
        # Match custom nodes to graph nodes (by SMILES or molecular formula)
        nodes_to_remove = []
        node_details = []
        
        for custom_node in custom_nodes:
            # First try exact SMILES match
            if custom_node in G.nodes():
                nodes_to_remove.append(custom_node)
                formula = G.nodes[custom_node].get('molFormula', 'Unknown')
                node_details.append((custom_node, formula, 'SMILES match'))
            else:
                # Try matching by molecular formula
                found = False
                for node in G.nodes():
                    node_formula = G.nodes[node].get('molFormula', '')
                    if node_formula == custom_node:
                        nodes_to_remove.append(node)
                        node_details.append((node, node_formula, 'Formula match'))
                        found = True
                        break
                
                if not found:
                    print(f"  ⚠️  Warning: Could not find node matching '{custom_node}'")
        
        if not nodes_to_remove:
            print("  ❌ Error: No matching nodes found in graph")
            return results
        
        print(f"\nNodes to remove ({len(nodes_to_remove)} found):")
        for rank, (smile, formula, match_type) in enumerate(node_details, 1):
            print(f"  {rank}. {formula} (SMILES: {smile[:50]}...) - {match_type}")
        
        # Create modified graph (remove these nodes)
        G_modified = G.copy()
        G_modified.remove_nodes_from(nodes_to_remove)
        
        # Calculate modified graph statistics
        modified_stats = {
            'nodes': G_modified.number_of_nodes(),
            'edges': G_modified.number_of_edges(),
            'density': nx.density(G_modified) if G_modified.number_of_nodes() > 0 else 0,
            'avg_degree': sum(dict(G_modified.degree()).values()) / G_modified.number_of_nodes() if G_modified.number_of_nodes() > 0 else 0,
        }
        
        try:
            modified_stats['avg_shortest_path'] = nx.average_shortest_path_length(G_modified)
        except:
            modified_stats['avg_shortest_path'] = 'N/A (disconnected)'
        
        try:
            largest_cc = max(nx.weakly_connected_components(G_modified), key=len)
            modified_stats['largest_component_size'] = len(largest_cc)
            modified_stats['largest_component_fraction'] = len(largest_cc) / G_modified.number_of_nodes() if G_modified.number_of_nodes() > 0 else 0
        except:
            modified_stats['largest_component_size'] = G_modified.number_of_nodes()
            modified_stats['largest_component_fraction'] = 1.0 if G_modified.number_of_nodes() > 0 else 0
        
        # Calculate changes
        changes = {
            'nodes_removed': original_stats['nodes'] - modified_stats['nodes'],
            'edges_removed': original_stats['edges'] - modified_stats['edges'],
            'density_change': modified_stats['density'] - original_stats['density'],
            'avg_degree_change': modified_stats['avg_degree'] - original_stats['avg_degree'],
        }
        
        print(f"\nModified Graph Statistics (after removing {len(nodes_to_remove)} custom nodes):")
        print(f"  Nodes: {modified_stats['nodes']} (removed {changes['nodes_removed']})")
        print(f"  Edges: {modified_stats['edges']} (removed {changes['edges_removed']})")
        print(f"  Density: {modified_stats['density']:.4f} (change: {changes['density_change']:+.4f})")
        print(f"  Average Degree: {modified_stats['avg_degree']:.2f} (change: {changes['avg_degree_change']:+.2f})")
        print(f"  Average Shortest Path: {modified_stats['avg_shortest_path']}")
        print(f"  Largest Component: {modified_stats['largest_component_size']} nodes ({modified_stats['largest_component_fraction']:.1%})")
        
        # Calculate impact percentage
        impact_metrics = {
            'edges_lost_percent': (changes['edges_removed'] / original_stats['edges'] * 100) if original_stats['edges'] > 0 else 0,
            'component_fragmentation': (1 - modified_stats['largest_component_fraction'] / original_stats['largest_component_fraction']) * 100 if original_stats['largest_component_fraction'] > 0 else 0,
        }
        
        print(f"\nImpact Assessment:")
        print(f"  Edge loss: {impact_metrics['edges_lost_percent']:.1f}% of total edges")
        print(f"  Component fragmentation: {impact_metrics['component_fragmentation']:.1f}%")
        
        # Identify orphaned/unreachable nodes
        largest_cc = max(nx.weakly_connected_components(G_modified), key=len)
        orphaned_nodes = [node for node in G_modified.nodes() if node not in largest_cc]
        
        if orphaned_nodes:
            print(f"\n⚠️  Orphaned/Unreachable Nodes ({len(orphaned_nodes)} molecules):")
            orphaned_details = []
            for node in orphaned_nodes:
                formula = G_modified.nodes[node].get('molFormula', 'Unknown')
                orphaned_details.append((node, formula))
                print(f"     • {formula} (SMILES: {node[:60]}...)")
            
            # Create visualization of orphaned nodes
            _visualize_orphaned_nodes(orphaned_details, output_dir, graph_name)
        else:
            print(f"\n✅ No orphaned nodes - network remains fully connected!")
        
        # Store results
        results['removal_tests']['custom'] = {
            'removed_nodes': node_details,
            'original_stats': original_stats.copy(),
            'modified_stats': modified_stats,
            'changes': changes,
            'impact': impact_metrics,
            'orphaned_nodes': orphaned_details if orphaned_nodes else []
        }
        
    else:
        # Original metric-based removal logic
        for metric in metrics:
            print(f"\n{'='*80}")
            print(f"Testing removal of top {top_n} nodes by {metric.replace('_', ' ').title()}")
            print('='*80)
            
            # Calculate centrality
            if metric == 'betweenness_centrality':
                centrality = nx.betweenness_centrality(G)
            elif metric == 'degree_centrality':
                centrality = nx.degree_centrality(G)
            elif metric == 'in_degree':
                centrality = {node: G.in_degree(node) for node in G.nodes()}
            elif metric == 'out_degree':
                centrality = {node: G.out_degree(node) for node in G.nodes()}
            else:
                print(f"Unknown metric: {metric}, skipping...")
                continue
            
            # Get top N nodes
            top_nodes = sorted(centrality.items(), key=lambda x: x[1], reverse=True)[:top_n]
            
            print(f"\nTop {top_n} nodes to remove:")
            for rank, (smile, value) in enumerate(top_nodes, 1):
                formula = G.nodes[smile].get('molFormula', 'Unknown')
                print(f"  {rank}. {formula} (SMILES: {smile[:50]}...) - {metric}: {value:.4f}")
            
            # Create modified graph (remove these nodes)
            G_modified = G.copy()
            nodes_to_remove = [smile for smile, _ in top_nodes]
            G_modified.remove_nodes_from(nodes_to_remove)
            
            # Calculate modified graph statistics
            modified_stats = {
                'nodes': G_modified.number_of_nodes(),
                'edges': G_modified.number_of_edges(),
                'density': nx.density(G_modified) if G_modified.number_of_nodes() > 0 else 0,
                'avg_degree': sum(dict(G_modified.degree()).values()) / G_modified.number_of_nodes() if G_modified.number_of_nodes() > 0 else 0,
            }
            
            try:
                modified_stats['avg_shortest_path'] = nx.average_shortest_path_length(G_modified)
            except:
                modified_stats['avg_shortest_path'] = 'N/A (disconnected)'
            
            try:
                largest_cc = max(nx.weakly_connected_components(G_modified), key=len)
                modified_stats['largest_component_size'] = len(largest_cc)
                modified_stats['largest_component_fraction'] = len(largest_cc) / G_modified.number_of_nodes() if G_modified.number_of_nodes() > 0 else 0
            except:
                modified_stats['largest_component_size'] = G_modified.number_of_nodes()
                modified_stats['largest_component_fraction'] = 1.0 if G_modified.number_of_nodes() > 0 else 0
            
            # Calculate changes
            changes = {
                'nodes_removed': original_stats['nodes'] - modified_stats['nodes'],
                'edges_removed': original_stats['edges'] - modified_stats['edges'],
                'density_change': modified_stats['density'] - original_stats['density'],
                'avg_degree_change': modified_stats['avg_degree'] - original_stats['avg_degree'],
            }
            
            print(f"\nModified Graph Statistics (after removing {top_n} nodes):")
            print(f"  Nodes: {modified_stats['nodes']} (removed {changes['nodes_removed']})")
            print(f"  Edges: {modified_stats['edges']} (removed {changes['edges_removed']})")
            print(f"  Density: {modified_stats['density']:.4f} (change: {changes['density_change']:+.4f})")
            print(f"  Average Degree: {modified_stats['avg_degree']:.2f} (change: {changes['avg_degree_change']:+.2f})")
            print(f"  Average Shortest Path: {modified_stats['avg_shortest_path']}")
            print(f"  Largest Component: {modified_stats['largest_component_size']} nodes ({modified_stats['largest_component_fraction']:.1%})")
            
            # Calculate impact percentage
            impact_metrics = {
                'edges_lost_percent': (changes['edges_removed'] / original_stats['edges'] * 100) if original_stats['edges'] > 0 else 0,
                'component_fragmentation': (1 - modified_stats['largest_component_fraction'] / original_stats['largest_component_fraction']) * 100 if original_stats['largest_component_fraction'] > 0 else 0,
            }
            
            print(f"\nImpact Assessment:")
            print(f"  Edge loss: {impact_metrics['edges_lost_percent']:.1f}% of total edges")
            print(f"  Component fragmentation: {impact_metrics['component_fragmentation']:.1f}%")
            
            # Identify orphaned/unreachable nodes
            largest_cc_nodes = max(nx.weakly_connected_components(G_modified), key=len)
            orphaned_nodes = [node for node in G_modified.nodes() if node not in largest_cc_nodes]
            
            orphaned_details = []
            if orphaned_nodes:
                print(f"\n⚠️  Orphaned/Unreachable Nodes ({len(orphaned_nodes)} molecules):")
                for node in orphaned_nodes:
                    formula = G_modified.nodes[node].get('molFormula', 'Unknown')
                    orphaned_details.append((node, formula))
                    print(f"     • {formula} (SMILES: {node[:60]}...)")
                
                # Create visualization of orphaned nodes
                _visualize_orphaned_nodes(orphaned_details, output_dir, f"{graph_name}_{metric}")
            else:
                print(f"\n✅ No orphaned nodes - network remains fully connected!")
            
            # Store results
            results['removal_tests'][metric] = {
                'removed_nodes': [(smile, G.nodes[smile].get('molFormula', 'Unknown'), value) for smile, value in top_nodes],
                'original_stats': original_stats.copy(),
                'modified_stats': modified_stats,
                'changes': changes,
                'impact': impact_metrics,
                'orphaned_nodes': orphaned_details
            }
    
    # Save results to CSV
    output_path = Path(output_dir)
    output_path.mkdir(parents=True, exist_ok=True)
    csv_file = output_path / f"node_removal_analysis_{graph_name}.csv"
    
    import csv
    with open(csv_file, 'w', newline='') as f:
        writer = csv.writer(f)
        writer.writerow(['Metric', 'Statistic', 'Original', 'After Removal', 'Change', 'Impact %'])
        
        for metric, data in results['removal_tests'].items():
            writer.writerow([])  # Blank line
            if metric == 'custom':
                writer.writerow(['=== Custom Node Removal ==='])
            else:
                writer.writerow([f"=== {metric.replace('_', ' ').title()} ==="])
            writer.writerow(['Removed Nodes:'])
            for node_info in data['removed_nodes']:
                if metric == 'custom':
                    # Custom nodes: (smile, formula, match_type)
                    smile, formula, match_type = node_info
                    writer.writerow(['', formula, smile[:50], match_type])
                else:
                    # Metric-based nodes: (smile, formula, centrality_value)
                    smile, formula, value = node_info
                    writer.writerow(['', formula, smile[:50], f'{value:.4f}'])
            writer.writerow([])
            
            orig = data['original_stats']
            mod = data['modified_stats']
            changes = data['changes']
            
            writer.writerow([metric, 'Nodes', orig['nodes'], mod['nodes'], changes['nodes_removed']])
            writer.writerow([metric, 'Edges', orig['edges'], mod['edges'], changes['edges_removed'], f"{data['impact']['edges_lost_percent']:.1f}%"])
            writer.writerow([metric, 'Density', f"{orig['density']:.4f}", f"{mod['density']:.4f}", f"{changes['density_change']:+.4f}"])
            writer.writerow([metric, 'Avg Degree', f"{orig['avg_degree']:.2f}", f"{mod['avg_degree']:.2f}", f"{changes['avg_degree_change']:+.2f}"])
            writer.writerow([metric, 'Largest Component', orig['largest_component_size'], mod['largest_component_size'], '', f"{data['impact']['component_fragmentation']:.1f}%"])
            
            # Add orphaned nodes if any
            if 'orphaned_nodes' in data and data['orphaned_nodes']:
                writer.writerow([])
                writer.writerow(['Orphaned/Unreachable Nodes:'])
                for smile, formula in data['orphaned_nodes']:
                    writer.writerow(['', formula, smile[:70]])
                writer.writerow(['', f"Total orphaned: {len(data['orphaned_nodes'])} molecules"])
    
    print(f"\n✅ Node removal analysis saved to: {csv_file}")
    
    return results


def test_individual_graphs(graph_files, output_dir=None, top_n=5):
    """
    Create individual bar graphs for each graph file.
    
    Args:
        graph_files (list): List of paths to .graphml or .gexf files
        output_dir (str): Directory to save output (default: same as graph file)
        top_n (int): Number of top molecules to display
    """
    all_data = {}
    
    for graph_file in graph_files:
        graph_path = Path(graph_file)
        
        if not graph_path.exists():
            print(f"❌ Error: Graph file not found: {graph_file}")
            continue
        
        print(f"\n{'='*80}")
        print(f"Processing: {graph_path.name}")
        print('='*80)
        
        # Load the graph
        if graph_path.suffix == '.graphml':
            G = nx.read_graphml(str(graph_path))
        elif graph_path.suffix == '.gexf':
            G = nx.read_gexf(str(graph_path))
        else:
            print(f"❌ Error: Unsupported file format. Use .graphml or .gexf")
            continue
        
        print(f"Loaded graph with {len(G.nodes)} nodes and {len(G.edges)} edges")
        
        # Determine output directory
        if output_dir is None:
            out_dir = graph_path.parent
        else:
            out_dir = Path(output_dir)
            out_dir.mkdir(parents=True, exist_ok=True)
        
        # Extract graph name from file, including parent directory path for uniqueness
        # This ensures graphs with same filename but different paths (Cl-graph vs OH-graph) are distinguished
        graph_name_parts = []
        
        # Check if path contains Cl-graph or OH-graph to make unique names
        path_str = str(graph_path)
        if 'Cl-graph' in path_str or 'Cl_graph' in path_str:
            graph_name_parts.append('Cl-graph')
        elif 'OH-graph' in path_str or 'OH_graph' in path_str:
            graph_name_parts.append('OH-graph')
        
        # Add the base filename
        graph_name_parts.append(graph_path.stem)
        graph_name = '_'.join(graph_name_parts) if graph_name_parts else graph_path.stem
        
        # Store all analysis data
        graph_data = {}
        
        # Generate degree centrality bar graph
        if ANALYZE_DEGREE_CENTRALITY:
            print("\n--- Degree Centrality Analysis ---")
            degree_out_dir = out_dir / "degree_centrality"
            degree_out_dir.mkdir(parents=True, exist_ok=True)
            degree_data = create_degree_centrality_connections_bar_graph(G, degree_out_dir, graph_name, top_n=top_n)
            if degree_data:
                graph_data['degree_centrality'] = degree_data
        
        # Generate in-degree bar graph
        if ANALYZE_IN_DEGREE:
            print("\n--- In-Degree Analysis ---")
            in_degree_out_dir = out_dir / "in_degree"
            in_degree_out_dir.mkdir(parents=True, exist_ok=True)
            in_deg_data = create_in_degree_bar_graph(G, in_degree_out_dir, graph_name, top_n=top_n)
            if in_deg_data:
                graph_data['in_degree'] = in_deg_data
        
        # Generate out-degree bar graph
        if ANALYZE_OUT_DEGREE:
            print("\n--- Out-Degree Analysis ---")
            out_degree_out_dir = out_dir / "out_degree"
            out_degree_out_dir.mkdir(parents=True, exist_ok=True)
            out_deg_data = create_out_degree_bar_graph(G, out_degree_out_dir, graph_name, top_n=top_n)
            if out_deg_data:
                graph_data['out_degree'] = out_deg_data
        
        # Generate betweenness centrality bar graph
        if ANALYZE_BETWEENNESS_CENTRALITY:
            print("\n--- Betweenness Centrality Analysis ---")
            betweenness_out_dir = out_dir / "betweenness_centrality"
            betweenness_out_dir.mkdir(parents=True, exist_ok=True)
            betweenness_data = create_betweenness_centrality_bar_graph(G, betweenness_out_dir, graph_name, top_n=top_n)
            if betweenness_data:
                graph_data['betweenness_centrality'] = betweenness_data
        
        # Generate combined centrality molecule grid (only if both out-degree and betweenness are enabled)
        if ANALYZE_OUT_DEGREE and ANALYZE_BETWEENNESS_CENTRALITY:
            print("\n--- Combined Centrality Molecule Grid ---")
            combined_out_dir = out_dir / "combined_centrality"
            combined_out_dir.mkdir(parents=True, exist_ok=True)
            combined_result = create_combined_centrality_molecule_grid(G, combined_out_dir, graph_name, top_n=top_n)
            if combined_result:
                print("✅ Combined centrality molecule grid created")
        
        # Perform node removal analysis (robustness testing)
        if PERFORM_NODE_REMOVAL_ANALYSIS:
            print("\n--- Node Removal Robustness Analysis ---")
            robustness_out_dir = out_dir / "node_removal_analysis"
            robustness_out_dir.mkdir(parents=True, exist_ok=True)
            robustness_results = analyze_graph_robustness(
                G, robustness_out_dir, graph_name, 
                top_n=NODE_REMOVAL_TOP_N,
                metrics=NODE_REMOVAL_METRICS,
                custom_nodes=CUSTOM_NODES_TO_REMOVE
            )
            if robustness_results:
                graph_data['robustness'] = robustness_results
        
        if graph_data:
            all_data[graph_name] = graph_data
            print(f"✅ Successfully created bar graph for {graph_name}")
    
    return all_data

def test_comparison_graph(graph_files, output_dir, top_n=5):
    """
    Create a comparison bar graph from multiple graph files.
    
    Args:
        graph_files (list): List of paths to .graphml or .gexf files
        output_dir (str): Directory to save output
        top_n (int): Number of top molecules to display per graph
    """
    print(f"\n{'='*80}")
    print("CREATING COMPARISON GRAPH")
    print('='*80)
    
    # First, get data from all graphs
    all_data = test_individual_graphs(graph_files, output_dir, top_n)
    
    if len(all_data) < 2:
        print(f"\n⚠️  Need at least 2 graphs for comparison. Found {len(all_data)}.")
        return
    
    # Create comparison directory
    output_path = Path(output_dir)
    output_path.mkdir(parents=True, exist_ok=True)
    
    # Generate comparison graphs
    print(f"\n{'='*80}")
    print("GENERATING COMBINED COMPARISONS")
    print('='*80)
    
    # Extract data for each analysis type
    degree_centrality_data = {}
    in_degree_data = {}
    out_degree_data = {}
    betweenness_centrality_data = {}
    
    for graph_name, graph_data in all_data.items():
        if 'degree_centrality' in graph_data:
            degree_centrality_data[graph_name] = graph_data['degree_centrality']
        if 'in_degree' in graph_data:
            in_degree_data[graph_name] = graph_data['in_degree']
        if 'out_degree' in graph_data:
            out_degree_data[graph_name] = graph_data['out_degree']
        if 'betweenness_centrality' in graph_data:
            betweenness_centrality_data[graph_name] = graph_data['betweenness_centrality']
    
    # Create degree centrality comparison
    if ANALYZE_DEGREE_CENTRALITY and len(degree_centrality_data) > 1:
        print("\n--- Creating Degree Centrality Comparison ---")
        degree_comp_dir = output_path / "degree_centrality"
        degree_comp_dir.mkdir(parents=True, exist_ok=True)
        result = create_combined_degree_centrality_comparison(degree_centrality_data, degree_comp_dir, top_n=top_n)
        if result:
            print("✅ Degree centrality comparison created")
        
        # Create persistence analysis
        print("\n--- Creating Degree Centrality Persistence Analysis ---")
        result = create_persistence_analysis(degree_centrality_data, degree_comp_dir, 
                                            metric_name='degree_centrality', top_n=top_n)
        if result:
            print("✅ Degree centrality persistence analysis created")
    
    # Create in-degree comparison
    if ANALYZE_IN_DEGREE and len(in_degree_data) > 1:
        print("\n--- Creating In-Degree Comparison ---")
        in_degree_comp_dir = output_path / "in_degree"
        in_degree_comp_dir.mkdir(parents=True, exist_ok=True)
        result = create_in_degree_comparison(in_degree_data, in_degree_comp_dir, top_n=top_n)
        if result:
            print("✅ In-degree comparison created")
        
        # Create persistence analysis
        print("\n--- Creating In-Degree Persistence Analysis ---")
        result = create_persistence_analysis(in_degree_data, in_degree_comp_dir, 
                                            metric_name='in_degree', top_n=top_n)
        if result:
            print("✅ In-degree persistence analysis created")
    
    # Create out-degree comparison
    if ANALYZE_OUT_DEGREE and len(out_degree_data) > 1:
        print("\n--- Creating Out-Degree Comparison ---")
        out_degree_comp_dir = output_path / "out_degree"
        out_degree_comp_dir.mkdir(parents=True, exist_ok=True)
        result = create_out_degree_comparison(out_degree_data, out_degree_comp_dir, top_n=top_n)
        if result:
            print("✅ Out-degree comparison created")
        
        # Create persistence analysis
        print("\n--- Creating Out-Degree Persistence Analysis ---")
        result = create_persistence_analysis(out_degree_data, out_degree_comp_dir, 
                                            metric_name='out_degree', top_n=top_n)
        if result:
            print("✅ Out-degree persistence analysis created")
    
    # Create betweenness centrality comparison
    if ANALYZE_BETWEENNESS_CENTRALITY and len(betweenness_centrality_data) > 1:
        print("\n--- Creating Betweenness Centrality Comparison ---")
        betweenness_comp_dir = output_path / "betweenness_centrality"
        betweenness_comp_dir.mkdir(parents=True, exist_ok=True)
        result = create_combined_betweenness_centrality_comparison(betweenness_centrality_data, betweenness_comp_dir, top_n=top_n)
        if result:
            print("✅ Betweenness centrality comparison created")
        
        # Create persistence analysis
        print("\n--- Creating Betweenness Centrality Persistence Analysis ---")
        result = create_persistence_analysis(betweenness_centrality_data, betweenness_comp_dir, 
                                            metric_name='betweenness_centrality', top_n=top_n)
        if result:
            print("✅ Betweenness centrality persistence analysis created")
    
    print(f"\n✅ Successfully created all comparison graphs!")
    print(f"📊 Output saved to: {output_path}")


if __name__ == "__main__":
    print(f"\n{'='*80}")
    print("DEGREE CENTRALITY CONNECTIONS BAR GRAPH GENERATOR")
    print('='*80)
    
    # Determine which mode to use
    if SINGLE_GRAPH_FILE is not None:
        # Single graph mode
        graph_files = [SINGLE_GRAPH_FILE]
        print("Mode: Single Graph")
    elif GRAPH_FILES:
        # Multiple graphs mode
        graph_files = GRAPH_FILES
        print(f"Mode: Multiple Graphs ({len(graph_files)} graphs)")
    else:
        print("❌ ERROR: No graph files configured!")
        print("\nPlease edit the CONFIGURATION section at the top of this file:")
        print("  - Set SINGLE_GRAPH_FILE for single graph mode, OR")
        print("  - Add paths to GRAPH_FILES list for multiple graph mode")
        print("\nExample:")
        print('  SINGLE_GRAPH_FILE = "Results/isopentane_extracted_20251030/reaction_network_isopentane_extracted.graphml"')
        print("\nOr for comparison:")
        print('  GRAPH_FILES = [')
        print('      "Results/isopentane_extracted_20251030/reaction_network_isopentane_extracted.graphml",')
        print('      "Results/n-Pentane_extracted_20251030/reaction_network_n-Pentane_extracted.graphml",')
        print('  ]')
        exit(1)
    
    print(f"Graph files: {len(graph_files)}")
    print(f"Top N molecules: {TOP_N}")
    print(f"Output directory: {OUTPUT_DIR if OUTPUT_DIR else 'Same as graph files'}")
    print('='*80)
    
    if len(graph_files) == 1:
        # Single graph mode
        print("\n🔄 Processing single graph...")
        test_individual_graphs(graph_files, OUTPUT_DIR, TOP_N)
        print("\n✅ Done!")
    else:
        # Multiple graphs - create individual + comparison
        print("\n🔄 Processing multiple graphs...")
        output_dir = OUTPUT_DIR
        if output_dir is None:
            output_dir = Path(graph_files[0]).parent / "comparison"
            print(f"📁 Using default output directory: {output_dir}")
        test_comparison_graph(graph_files, output_dir, TOP_N)
        print("\n✅ Done!")

