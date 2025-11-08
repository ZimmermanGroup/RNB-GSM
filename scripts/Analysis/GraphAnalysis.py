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
import matplotlib.pyplot as plt
import matplotlib
matplotlib.use('Agg')  # Use non-interactive backend for saving figures




def save_laplacian_matrix(G: nx.Graph, output_dir: Path, timestamp: str):
    """
    Calculate and save the Laplacian matrix of the graph.
    
    Args:
        G (nx.Graph): The NetworkX graph
        output_dir (Path): Directory to save the output
        timestamp (str): Timestamp string for the filename
    """
    import numpy as np
    try:
        # Calculate Laplacian matrix
        L = nx.laplacian_matrix(G).toarray()
        
        # Get node labels (SMILES) to understand the matrix rows/columns
        node_labels = list(G.nodes())
        
        # Save as CSV with row/column labels
        csv_file = output_dir / f"laplacian_matrix_{timestamp}.csv"
        
        # Create a DataFrame with row and column labels
        import pandas as pd
        df = pd.DataFrame(L, index=node_labels, columns=node_labels)
        
        # Save to CSV
        df.to_csv(csv_file)
        
        # Also save in NumPy format for easier loading in analysis
        np_file = output_dir / f"laplacian_matrix_{timestamp}.npy"
        np.save(np_file, L)
        
        # Save node mapping separately
        node_map_file = output_dir / f"node_mapping_{timestamp}.csv"
        node_df = pd.DataFrame({
            'index': range(len(node_labels)),
            'smile': node_labels,
            'molFormula': [G.nodes[n]['molFormula'] for n in node_labels]
        })
        node_df.to_csv(node_map_file, index=False)
        
        # Get basic spectral properties
        try:
            eigenvalues = np.linalg.eigvalsh(L)
            # Sort eigenvalues
            eigenvalues.sort()
            
            # Save eigenvalues
            eig_file = output_dir / f"eigenvalues_{timestamp}.csv"
            pd.DataFrame({'eigenvalue': eigenvalues}).to_csv(eig_file, index=False)
            
            # Calculate algebraic connectivity (second smallest eigenvalue)
            if len(eigenvalues) > 1:
                algebraic_connectivity = eigenvalues[1]
                
                # Get spectral gap
                spectral_gap = eigenvalues[1] - eigenvalues[0]
                
                # Print spectral information
                print(f"Algebraic connectivity: {algebraic_connectivity:.6f}")
                print(f"Spectral gap: {spectral_gap:.6f}")
                print(f"Smallest 5 eigenvalues: {eigenvalues[:5]}")
                print(f"Largest 5 eigenvalues: {eigenvalues[-5:] if len(eigenvalues) >= 5 else eigenvalues[-len(eigenvalues):]}")
                
        except Exception as e:
            print(f"Could not calculate eigenvalues: {e}")
        
        print(f"Laplacian matrix saved to {csv_file}")
        print(f"Node mapping saved to {node_map_file}")
        
        # Print matrix dimensions and a small sample
        print(f"Laplacian matrix dimensions: {L.shape[0]}×{L.shape[1]}")
        print("Sample of Laplacian matrix (5×5):")
        if L.shape[0] > 5 and L.shape[1] > 5:
            print(L[:5, :5])
        else:
            print(L)
            
        return L
        
    except Exception as e:
        print(f"Error saving Laplacian matrix: {str(e)}")
        return None

def save_centrality_visualizations(G: nx.Graph, output_dir: Path, timestamp: str):
    """
    Save RDKit visualizations of the most central molecules for different centrality metrics.
    All top molecules for each metric are combined into a single image.
    
    Args:
        G (nx.Graph): The NetworkX graph
        output_dir (Path): Directory to save the output
        timestamp (str): Timestamp string for the filename
    """
    # First, check if G is None
    if G is None:
        print("Error: Cannot visualize centrality for None graph")
        return None
    
    # Create directory for centrality visualizations
    centrality_dir = output_dir / f"central_molecules_{timestamp}"
    centrality_dir.mkdir(exist_ok=True)
    
    # Define centrality measures to extract from graph
    centrality_metrics = [
        'degree_centrality',
        'betweenness_centrality',
        'closeness_centrality',
        'eigenvector_centrality',
        'pagerank'
    ]
    
    # For each centrality measure, get top molecules and save combined image
    centrality_report = []
    
    for metric_name in centrality_metrics:
        print(f"\nProcessing {metric_name} visualization...")
        try:
            # Get centrality values from graph nodes
            centrality = nx.get_node_attributes(G, metric_name)
            
            # Skip if metric wasn't calculated
            if not centrality:
                print(f"No {metric_name} data found in graph.")
                continue
                
            # Get top N molecules
            top_count = 9  # 3x3 grid
            top_molecules = sorted(centrality.items(), key=lambda x: x[1], reverse=True)[:top_count]
            
            # Create RDKit molecule objects for visualization
            mols = []
            legends = []
            
            print(f"\nTop {len(top_molecules)} molecules by {metric_name}:")
            for rank, (smile, value) in enumerate(top_molecules):
                try:
                    # Convert SMILES to RDKit molecule
                    mol = Chem.MolFromSmiles(smile)
                    if mol is None:
                        print(f"Could not parse SMILES: {smile}")
                        continue
                    
                    # Get node attributes for title
                    mol_formula = G.nodes[smile]['molFormula']
                    iteration = G.nodes[smile]['iteration']
                    
                    # Add to molecules list
                    mols.append(mol)
                    
                    # Create legend for this molecule
                    legend = f"#{rank+1}: {mol_formula}\n smile: {smile}\n Iter: {iteration}\nValue: {value:.4f}"
                    legends.append(legend)
                    
                    # Print information
                    print(f"  Rank {rank+1}: {mol_formula} - {value:.4f} (Iteration {iteration})")
                    
                    # Add to report
                    centrality_report.append({
                        'Metric': metric_name,
                        'Rank': rank + 1, 
                        'SMILES': smile,
                        'Molecular Formula': mol_formula,
                        'Value': value,
                        'Iteration': iteration
                    })
                except Exception as e:
                    print(f"Error processing molecule {smile}: {str(e)}")
                    continue
            
            if not mols:
                print(f"No valid molecules found for {metric_name}")
                continue
                
            # Create grid image of all top molecules
            img = Draw.MolsToGridImage(
                mols,
                molsPerRow=3,  # 3x3 grid
                subImgSize=(300, 300),
                legends=legends,
                useSVG=False,
                returnPNG=False
            )
            
            # Save the combined image
            combined_file = centrality_dir / f"{metric_name}_top_{len(mols)}.png"
            img.save(str(combined_file))
            print(f"Saved combined {metric_name} visualization to {combined_file}")
            
            # Create summary file
            summary_file = centrality_dir / f"{metric_name}_top10.csv"
            summary_data = [item for item in centrality_report if item['Metric'] == metric_name]
            pd.DataFrame(summary_data).to_csv(summary_file, index=False)
            print(f"Saved {metric_name} summary to {summary_file}")
            
        except Exception as e:
            print(f"Error processing {metric_name}: {str(e)}")
    
    # Create combined report
    report_file = centrality_dir / "centrality_metrics_report.csv"
    pd.DataFrame(centrality_report).to_csv(report_file, index=False)
    print(f"\nCombined centrality report saved to {report_file}")
    
    # Create HTML visualization with all metrics
    html_file = centrality_dir / "centrality_visualization.html"
    try:
        html_content = [
            '<!DOCTYPE html>',
            '<html>',
            '<head>',
            '    <title>Reaction Network Centrality Analysis</title>',
            '    <style>',
            '        body { font-family: Arial, sans-serif; margin: 20px; }',
            '        h1, h2 { color: #2c3e50; }',
            '        .metric-section { margin-bottom: 30px; }',
            '        img { max-width: 100%; border: 1px solid #ddd; }',
            '        table { border-collapse: collapse; width: 100%; margin-top: 20px; }',
            '        th, td { border: 1px solid #ddd; padding: 8px; text-align: left; }',
            '        th { background-color: #f2f2f2; }',
            '    </style>',
            '</head>',
            '<body>',
            f'    <h1>Reaction Network Centrality Analysis - {timestamp}</h1>',
            f'    <p>Graph with {len(G.nodes)} nodes and {len(G.edges)} edges</p>'
        ]
        
        # Add section for each metric
        for metric_name in centrality_metrics:
            metric_data = [item for item in centrality_report if item['Metric'] == metric_name]
            if not metric_data:
                continue
                
            combined_img_path = f"{metric_name}_top_{min(9, len(metric_data))}.png"
            if (centrality_dir / combined_img_path).exists():
                html_content.extend([
                    f'    <div class="metric-section">',
                    f'        <h2>{metric_name.replace("_", " ").title()} Analysis</h2>',
                    f'        <img src="{combined_img_path}" alt="{metric_name} top molecules">',
                    f'        <h3>Top {len(metric_data)} Molecules</h3>',
                    f'        <table>',
                    f'            <tr><th>Rank</th><th>Formula</th><th>Iteration</th><th>Value</th></tr>'
                ])
                
                # Add table rows for top molecules
                for item in metric_data:
                    html_content.append(
                        f'            <tr><td>{item["Rank"]}</td>'
                        f'<td>{item["Molecular Formula"]}</td>'
                        f'<td>{item["Iteration"]}</td>'
                        f'<td>{item["Value"]:.4f}</td></tr>'
                    )
                
                html_content.extend([
                    f'        </table>',
                    f'    </div>'
                ])
        
        # Close HTML
        html_content.extend([
            '</body>',
            '</html>'
        ])
        
        # Write HTML file
        with open(html_file, 'w') as f:
            f.write('\n'.join(html_content))
            
        print(f"Saved interactive HTML visualization to {html_file}")
        
    except Exception as e:
        print(f"Error creating HTML visualization: {str(e)}")
    
    return centrality_dir

def create_degree_centrality_connections_bar_graph(G: nx.Graph, output_dir: Path, graph_name: str, top_n: int = 5):
    """
    Create a bar graph showing the top molecules by degree centrality with their actual number of connections.
    
    Args:
        G (nx.Graph): The NetworkX graph
        output_dir (Path): Directory to save the output
        graph_name (str): Name of the graph (for labeling)
        top_n (int): Number of top molecules to display (default: 5)
        
    Returns:
        dict: Dictionary with molecule data for comparison graphs
    """
    print(f"\nCreating degree centrality connections bar graph for {graph_name} (top {top_n})...")
    
    try:
        # Get degree centrality values from graph nodes
        centrality = nx.get_node_attributes(G, 'degree_centrality')
        
        if not centrality:
            print("No degree_centrality data found in graph.")
            return None
        
        # Get total number of nodes
        total_nodes = len(G.nodes())
        
        # Get top N molecules by degree centrality
        top_molecules = sorted(centrality.items(), key=lambda x: x[1], reverse=True)[:top_n]
        
        # For each molecule, calculate actual number of connections
        molecule_data = []
        for smile, centrality_value in top_molecules:
            # Calculate actual connections: degree_centrality * (N - 1)
            actual_connections = centrality_value * (total_nodes - 1)
            
            # Get molecule information
            mol_formula = G.nodes[smile].get('molFormula', 'Unknown')
            iteration = G.nodes[smile].get('iteration', 'Unknown')
            
            # Also get in-degree and out-degree for reference
            in_degree = G.in_degree(smile)
            out_degree = G.out_degree(smile)
            
            molecule_data.append({
                'smile': smile,
                'formula': mol_formula,
                'centrality': centrality_value,
                'actual_connections': actual_connections,
                'in_degree': in_degree,
                'out_degree': out_degree,
                'iteration': iteration,
                'graph_name': graph_name
            })
            
            print(f"  {mol_formula}: {actual_connections:.1f} total connections (in: {in_degree}, out: {out_degree}), centrality={centrality_value:.4f}")
        
        # Create the bar graph
        fig, ax = plt.subplots(figsize=(12, 8))
        
        # Prepare data for plotting - use ranks instead of formulas
        ranks = list(range(1, len(molecule_data) + 1))
        connections = [d['actual_connections'] for d in molecule_data]
        
        # Create bar chart
        bars = ax.bar(ranks, connections, color='steelblue', alpha=0.8, edgecolor='black', linewidth=1.5)
        
        # Customize the plot
        ax.set_xlabel('Rank', fontsize=14, fontweight='bold')
        ax.set_ylabel('Total Number of Connections', fontsize=14, fontweight='bold')
        ax.set_title(f'Top {top_n} Molecules by Degree Centrality - {graph_name}\nTotal Number of Connections', 
                     fontsize=16, fontweight='bold', pad=20)
        
        # Set x-axis labels (just numbers, no #)
        ax.set_xticks(ranks)
        ax.set_xticklabels(ranks, fontsize=12)
        
        # Add value labels on top of bars
        for rank, bar, count in zip(ranks, bars, connections):
            height = bar.get_height()
            ax.text(bar.get_x() + bar.get_width()/2., height,
                   f'{count:.1f}',
                   ha='center', va='bottom', fontsize=11, fontweight='bold')
        
        # Add grid for better readability
        ax.grid(axis='y', alpha=0.3, linestyle='--')
        ax.set_axisbelow(True)
        
        # Adjust layout to prevent label cutoff
        plt.tight_layout()
        
        # Save the figure
        output_file = output_dir / f"degree_centrality_connections_{graph_name}.png"
        plt.savefig(output_file, dpi=300, bbox_inches='tight')
        print(f"Saved bar graph to {output_file}")
        
        # Also save as SVG for vector graphics
        svg_file = output_dir / f"degree_centrality_connections_{graph_name}.svg"
        plt.savefig(svg_file, format='svg', bbox_inches='tight')
        print(f"Saved SVG version to {svg_file}")
        
        plt.close()
        
        # Save data to CSV
        df = pd.DataFrame(molecule_data)
        csv_file = output_dir / f"degree_centrality_connections_{graph_name}.csv"
        df.to_csv(csv_file, index=False)
        print(f"Saved connection data to {csv_file}")
        
        # Generate transparent molecule images
        print(f"\nGenerating transparent molecule images...")
        generate_transparent_molecule_images(molecule_data, output_dir, graph_name)
        
        return molecule_data
        
    except Exception as e:
        print(f"Error creating degree centrality connections bar graph: {e}")
        import traceback
        traceback.print_exc()
        return None

def generate_transparent_molecule_images(molecule_data: List[Dict], output_dir: Path, graph_name: str):
    """
    Generate transparent SVG images for top central molecules.
    
    Args:
        molecule_data (List[Dict]): List of molecule data dictionaries
        output_dir (Path): Directory to save images
        graph_name (str): Name of the graph for organizing images
    """
    try:
        # Create subdirectory for transparent images
        images_dir = output_dir / "transparent_molecules"
        images_dir.mkdir(exist_ok=True)
        
        print(f"Saving transparent molecule images to {images_dir}")
        
        for i, mol_data in enumerate(molecule_data):
            smile = mol_data['smile']
            formula = mol_data['formula']
            rank = i + 1
            
            try:
                # Create RDKit molecule from SMILES
                mol = Chem.MolFromSmiles(smile)
                if mol is None:
                    print(f"  ⚠️  Could not parse SMILES for rank {rank}: {smile[:50]}...")
                    continue
                
                # Generate 2D coordinates
                from rdkit.Chem import AllChem
                AllChem.Compute2DCoords(mol)
                
                # Create SVG image (naturally transparent)
                drawer = Draw.MolDraw2DSVG(800, 800)  # SVG format for transparency
                drawer.DrawMolecule(mol)
                drawer.FinishDrawing()
                
                # Get SVG data
                svg_data = drawer.GetDrawingText()
                
                # Save as SVG file
                filename = f"rank{rank}_{formula.replace('/', '_')}_{graph_name}.svg"
                output_path = images_dir / filename
                
                with open(output_path, 'w') as f:
                    f.write(svg_data)
                
                print(f"  ✓ Rank {rank}: {formula} saved to {filename}")
                
            except Exception as e:
                print(f"  ✗ Error generating image for rank {rank} ({formula}): {e}")
                continue
        
        print(f"\n✓ Transparent molecule images (SVG) saved to {images_dir}")
        
    except Exception as e:
        print(f"Error generating transparent molecule images: {e}")
        import traceback
        traceback.print_exc()

def create_combined_degree_centrality_comparison(graphs_data: Dict[str, List[Dict]], output_dir: Path, top_n: int = 5):
    """
    Create a combined bar graph comparing top degree centrality molecules across multiple extracted graphs.
    
    Args:
        graphs_data (Dict[str, List[Dict]]): Dictionary mapping graph names to their molecule data
        output_dir (Path): Directory to save the output
        top_n (int): Number of top molecules to display per graph (default: 5)
    """
    print(f"\nCreating combined degree centrality comparison graph...")
    
    try:
        if not graphs_data or len(graphs_data) == 0:
            print("No graph data provided for comparison.")
            return None
        
        # Prepare data for grouped bar chart
        graph_names = list(graphs_data.keys())
        num_graphs = len(graph_names)
        
        # Create figure with appropriate size
        fig, ax = plt.subplots(figsize=(14, 8))
        
        # Set up bar positions
        x_positions = range(top_n)
        bar_width = 0.8 / num_graphs  # Distribute bars across available space
        colors = plt.cm.Set2(range(num_graphs))  # Use colormap for distinct colors
        
        # Plot bars for each graph
        all_data = []
        for i, (graph_name, molecule_data) in enumerate(graphs_data.items()):
            # Take top N molecules
            top_molecules = molecule_data[:top_n]
            
            # Extract data
            formulas = [d['formula'] for d in top_molecules]
            connections = [d['actual_connections'] for d in top_molecules]
            
            # Calculate bar positions for this graph
            positions = [x + (i - num_graphs/2 + 0.5) * bar_width for x in x_positions]
            
            # Create bars
            bars = ax.bar(positions, connections, bar_width, 
                         label=graph_name, color=colors[i], 
                         alpha=0.8, edgecolor='black', linewidth=1)
            
            # Add value labels on bars
            for bar, conn in zip(bars, connections):
                height = bar.get_height()
                ax.text(bar.get_x() + bar.get_width()/2., height,
                       f'{conn:.0f}',
                       ha='center', va='bottom', fontsize=9, fontweight='bold')
            
            # Store data for CSV
            for j, mol_data in enumerate(top_molecules):
                all_data.append({
                    'graph': graph_name,
                    'rank': j + 1,
                    'formula': mol_data['formula'],
                    'smile': mol_data['smile'],
                    'centrality': mol_data['centrality'],
                    'actual_connections': mol_data['actual_connections'],
                    'in_degree': mol_data['in_degree'],
                    'out_degree': mol_data['out_degree'],
                    'iteration': mol_data['iteration']
                })
        
        # Customize the plot
        ax.set_xlabel('Rank', fontsize=14, fontweight='bold')
        ax.set_ylabel('Total VOC Connections', fontsize=14, fontweight='bold')
        ax.set_title(f'Top {top_n} Molecules by Degree Centrality - Comparison\nTotal VOC Connections Across Networks', 
                     fontsize=16, fontweight='bold', pad=20)
        
        # Set x-axis labels (ranks without #)
        ax.set_xticks(x_positions)
        ax.set_xticklabels([i+1 for i in x_positions], fontsize=12)
        
        # Add legend
        ax.legend(loc='upper right', fontsize=11, framealpha=0.9)
        
        # Add grid for better readability
        ax.grid(axis='y', alpha=0.3, linestyle='--')
        ax.set_axisbelow(True)
        
        # Adjust layout
        plt.tight_layout()
        
        # Save the figure
        output_file = output_dir / f"degree_centrality_comparison_top{top_n}.png"
        plt.savefig(output_file, dpi=300, bbox_inches='tight')
        print(f"Saved comparison graph to {output_file}")
        
        # Also save as SVG
        svg_file = output_dir / f"degree_centrality_comparison_top{top_n}.svg"
        plt.savefig(svg_file, format='svg', bbox_inches='tight')
        print(f"Saved SVG version to {svg_file}")
        
        plt.close()
        
        # Save combined data to CSV
        df = pd.DataFrame(all_data)
        csv_file = output_dir / f"degree_centrality_comparison_top{top_n}.csv"
        df.to_csv(csv_file, index=False)
        print(f"Saved comparison data to {csv_file}")
        
        # Create detailed comparison table
        print("\n=== Comparison Summary ===")
        for graph_name in graph_names:
            graph_mols = [d for d in all_data if d['graph'] == graph_name]
            print(f"\n{graph_name}:")
            for mol in graph_mols[:top_n]:
                print(f"  #{mol['rank']}: {mol['formula']} - {mol['actual_connections']:.1f} connections")
        
        return output_file
        
    except Exception as e:
        print(f"Error creating combined comparison graph: {e}")
        import traceback
        traceback.print_exc()
        return None

def analyze_common_central_elements(root_molecules, graphs_dir, timestamp):
    """
    Identify molecules that appear as central elements in multiple reaction networks.
    This focuses specifically on finding common molecules that appear in the centrality 
    metrics of different networks, regardless of their rank.
    
    Args:
        root_molecules (list): List of dictionaries containing root molecule data
        graphs_dir (Path): Directory where individual graphs are stored
        timestamp (str): Timestamp string for consistent naming
    
    Returns:
        Path: Directory containing the common elements analysis
    """
    print("\n=== Analyzing Common Central Elements Across Networks ===")
    
    # Create directory for common elements analysis
    common_dir = graphs_dir / f"common_elements_{timestamp}"
    common_dir.mkdir(exist_ok=True)
    
    # Define centrality measures to analyze
    centrality_metrics = [
        'degree_centrality',
        'betweenness_centrality',
        'closeness_centrality',
        'eigenvector_centrality',
        'pagerank'
    ]
    
    # Get all individual graph directories
    graph_dirs = {}
    for mol_data in root_molecules:
        mol_name = mol_data["name"]
        mol_dir = graphs_dir / f"{mol_name}_{timestamp}"
        if mol_dir.exists():
            graph_dirs[mol_name] = mol_dir
    
    if not graph_dirs:
        print("No individual graph directories found. Run with create_individual_graphs=True first.")
        return None
    
    print(f"Analyzing common elements across {len(graph_dirs)} networks: {', '.join(graph_dirs.keys())}")
    
    # Dictionary to store molecules for each metric and network
    # Structure: {metric: {network_name: set(smiles)}}
    network_molecules = {metric: {name: set() for name in graph_dirs.keys()} for metric in centrality_metrics}
    
    # Dictionary to store molecule metadata
    # Structure: {smile: {'formula': formula, 'networks': {network: {'rank': rank, 'value': value}}}}
    molecule_data = {}
    
    # Load centrality data from each network
    for mol_name, mol_dir in graph_dirs.items():
        print(f"\nLoading centrality data from {mol_name}...")
        
        # Look for centrality report file
        centrality_dir = mol_dir / f"central_molecules_{mol_name}"
        if not centrality_dir.exists():
            centrality_dir = list(mol_dir.glob("central_molecules_*"))
            if not centrality_dir:
                print(f"No centrality data found for {mol_name}, skipping.")
                continue
            centrality_dir = centrality_dir[0]
        
        report_file = centrality_dir / "centrality_metrics_report.csv"
        if not report_file.exists():
            print(f"No centrality report file found for {mol_name}, skipping.")
            continue
        
        # Load centrality data
        try:
            centrality_data = pd.read_csv(report_file)
            
            # Process each metric
            for metric in centrality_metrics:
                # Filter data for this metric
                metric_data = centrality_data[centrality_data['Metric'] == metric]
                if metric_data.empty:
                    continue
                
                # Consider all molecules in top 20 for this metric
                top_molecules = metric_data.nsmallest(20, 'Rank')
                
                # Add to network_molecules
                for _, row in top_molecules.iterrows():
                    smile = row['SMILES']
                    network_molecules[metric][mol_name].add(smile)
                    
                    # Store molecule metadata
                    if smile not in molecule_data:
                        molecule_data[smile] = {
                            'formula': row['Molecular Formula'],
                            'networks': {}
                        }
                    
                    if mol_name not in molecule_data[smile]['networks']:
                        molecule_data[smile]['networks'][mol_name] = {}
                    
                    molecule_data[smile]['networks'][mol_name][metric] = {
                        'rank': row['Rank'],
                        'value': row['Value']
                    }
                    
        except Exception as e:
            print(f"Error processing centrality data for {mol_name}: {str(e)}")
    
    # Find common molecules across networks for each metric
    common_molecules = {}
    for metric in centrality_metrics:
        if len(graph_dirs) < 2:
            print(f"Need at least 2 networks to find common elements, skipping {metric}")
            continue
            
        # Start with all molecules from first network
        if not network_molecules[metric]:
            continue
            
        network_names = list(network_molecules[metric].keys())
        common_set = network_molecules[metric][network_names[0]]
        
        # Find intersection with all other networks
        for network in network_names[1:]:
            common_set = common_set.intersection(network_molecules[metric][network])
        
        # Store results
        common_molecules[metric] = common_set
        
        print(f"\nFound {len(common_set)} molecules common to all networks for {metric}")
    
    # Create reports for each metric
    all_common_data = []
    
    for metric in centrality_metrics:
        if metric not in common_molecules or not common_molecules[metric]:
            print(f"No common molecules found for {metric}, skipping")
            continue
        
        common_list = list(common_molecules[metric])
        print(f"\nCommon molecules for {metric}: {len(common_list)}")
        
        # Create detailed data for this metric
        metric_data = []
        for smile in common_list:
            formula = molecule_data[smile]['formula']
            
            # Calculate average rank and values across networks
            ranks = []
            values = []
            for network, data in molecule_data[smile]['networks'].items():
                if metric in data:
                    ranks.append(data[metric]['rank'])
                    values.append(data[metric]['value'])
            
            avg_rank = sum(ranks) / len(ranks) if ranks else None
            avg_value = sum(values) / len(values) if values else None
            
            # Networks where this molecule appears with this metric
            present_networks = [net for net, data in molecule_data[smile]['networks'].items() 
                               if metric in data]
            
            # Create entry for this molecule
            entry = {
                'SMILES': smile,
                'Molecular Formula': formula,
                'Metric': metric,
                'Common to All Networks': len(present_networks) == len(graph_dirs),
                'Network Count': len(present_networks),
                'Total Networks': len(graph_dirs),
                'Networks': ', '.join(present_networks),
                'Average Rank': avg_rank,
                'Average Value': avg_value
            }
            
            # Add network-specific data
            for network in graph_dirs.keys():
                if network in molecule_data[smile]['networks'] and metric in molecule_data[smile]['networks'][network]:
                    entry[f'Rank in {network}'] = molecule_data[smile]['networks'][network][metric]['rank']
                    entry[f'Value in {network}'] = molecule_data[smile]['networks'][network][metric]['value']
                else:
                    entry[f'Rank in {network}'] = None
                    entry[f'Value in {network}'] = None
            
            metric_data.append(entry)
            all_common_data.append(entry)
        
        # Sort by average rank
        metric_data.sort(key=lambda x: x['Average Rank'] if x['Average Rank'] is not None else float('inf'))
        
        # Save to CSV
        csv_file = common_dir / f"common_{metric}_molecules.csv"
        pd.DataFrame(metric_data).to_csv(csv_file, index=False)
        print(f"Saved common {metric} molecules to {csv_file}")
        
        # Visualize common molecules
        try:
            # Show top molecules (up to 9)
            vis_count = min(9, len(metric_data))
            mols_to_show = metric_data[:vis_count]
            
            # Create RDKit molecule objects
            mols = []
            legends = []
            
            for i, data in enumerate(mols_to_show):
                try:
                    mol = Chem.MolFromSmiles(data['SMILES'])
                    if mol is None:
                        print(f"Could not parse SMILES: {data['SMILES']}")
                        continue
                    
                    # Add to molecules list
                    mols.append(mol)
                    
                    # Create legend with rank in each network
                    network_ranks = []
                    for network in graph_dirs.keys():
                        rank_key = f'Rank in {network}'
                        if data[rank_key] is not None:
                            network_ranks.append(f"{network}: #{int(data[rank_key])}")
                    
                    legend = f"#{i+1}: {data['Molecular Formula']}\n{', '.join(network_ranks)}\nSMILES: {data['SMILES'][:30]}"
                    legends.append(legend)
                    
                except Exception as e:
                    print(f"Error processing molecule {data['SMILES']}: {str(e)}")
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
                img_file = common_dir / f"common_{metric}_molecules.png"
                img.save(str(img_file))
                print(f"Saved visualization of common {metric} molecules to {img_file}")
        except Exception as e:
            print(f"Error creating visualization for {metric}: {str(e)}")
    
    # Create comprehensive report of all common molecules
    if all_common_data:
        overall_report_file = common_dir / "common_molecules_report.csv"
        pd.DataFrame(all_common_data).to_csv(overall_report_file, index=False)
        print(f"\nSaved overall common molecules report to {overall_report_file}")
        
        # Find molecules that appear in multiple metrics
        cross_metric_common = {}
        for entry in all_common_data:
            smile = entry['SMILES']
            metric = entry['Metric']
            formula = entry['Molecular Formula']
            
            if smile not in cross_metric_common:
                cross_metric_common[smile] = {
                    'formula': formula,
                    'metrics': [metric]
                }
            else:
                cross_metric_common[smile]['metrics'].append(metric)
        
        # Create visualization of molecules common across metrics
        multi_metric_molecules = {smile: data for smile, data in cross_metric_common.items() 
                                 if len(data['metrics']) > 1}
        
        if multi_metric_molecules:
            # Sort by number of metrics
            sorted_multi_metrics = sorted(
                multi_metric_molecules.items(),
                key=lambda x: len(x[1]['metrics']),
                reverse=True
            )
            
            # Create CSV report
            cross_metric_file = common_dir / "cross_metric_common_molecules.csv"
            cross_metric_data = []
            
            for smile, data in sorted_multi_metrics:
                cross_metric_data.append({
                    'SMILES': smile,
                    'Molecular Formula': data['formula'],
                    'Metrics Count': len(data['metrics']),
                    'Metrics': ', '.join(data['metrics'])
                })
            
            pd.DataFrame(cross_metric_data).to_csv(cross_metric_file, index=False)
            print(f"Saved cross-metric common molecules to {cross_metric_file}")
            
            # Visualize top cross-metric molecules
            try:
                # Show top molecules (up to 9)
                vis_count = min(9, len(sorted_multi_metrics))
                vis_molecules = sorted_multi_metrics[:vis_count]
                
                # Create RDKit molecule objects
                mols = []
                legends = []
                
                for i, (smile, data) in enumerate(vis_molecules):
                    try:
                        mol = Chem.MolFromSmiles(smile)
                        if mol is None:
                            continue
                        
                        mols.append(mol)
                        legend = f"{data['formula']}\n{len(data['metrics'])} metrics\nSMILES: {smile[:30]}"
                        legends.append(legend)
                    except:
                        continue
                
                if mols:
                    # Create grid image
                    img = Draw.MolsToGridImage(
                        mols,
                        molsPerRow=3,
                        subImgSize=(300, 300),
                        legends=legends,
                        useSVG=False,
                        returnPNG=False
                    )
                    
                    # Save image
                    img_file = common_dir / "cross_metric_common_molecules.png"
                    img.save(str(img_file))
                    print(f"Saved visualization of cross-metric common molecules to {img_file}")
            except Exception as e:
                print(f"Error creating cross-metric visualization: {str(e)}")
        
        # Create HTML report
        html_file = common_dir / "common_elements_analysis.html"
        try:
            html_content = [
                '<!DOCTYPE html>',
                '<html>',
                '<head>',
                '    <title>Common Central Elements Analysis</title>',
                '    <style>',
                '        body { font-family: Arial, sans-serif; margin: 20px; }',
                '        h1, h2 { color: #2c3e50; }',
                '        .metric-section { margin-bottom: 40px; }',
                '        img { max-width: 100%; border: 1px solid #ddd; }',
                '        table { border-collapse: collapse; width: 100%; margin-top: 20px; }',
                '        th, td { border: 1px solid #ddd; padding: 8px; text-align: left; }',
                '        th { background-color: #f2f2f2; }',
                '        .highlight { background-color: #e6f7ff; }',
                '    </style>',
                '</head>',
                '<body>',
                f'    <h1>Common Central Elements Analysis</h1>',
                f'    <p>Analysis of molecules that appear as central elements across {len(graph_dirs)} networks: {", ".join(graph_dirs.keys())}</p>'
            ]
            
            # Add section for each metric
            for metric in centrality_metrics:
                if metric not in common_molecules or not common_molecules[metric]:
                    continue
                
                img_path = f"common_{metric}_molecules.png"
                if (common_dir / img_path).exists():
                    html_content.extend([
                        f'    <div class="metric-section">',
                        f'        <h2>{metric.replace("_", " ").title()} - Common Molecules</h2>',
                        f'        <p>Molecules that appear as central in {metric} across all analyzed networks.</p>',
                        f'        <img src="{img_path}" alt="Common {metric} molecules">',
                        f'        <h3>Rankings Across Networks</h3>',
                        f'        <table>',
                        f'            <tr><th>Formula</th>'
                    ])
                    
                    # Add column for each network
                    for network in graph_dirs.keys():
                        html_content.append(f'<th>Rank in {network}</th>')
                    
                    html_content.append('</tr>')
                    
                    # Filter data for this metric
                    metric_data = [item for item in all_common_data if item['Metric'] == metric]
                    metric_data.sort(key=lambda x: x['Average Rank'] if x['Average Rank'] is not None else float('inf'))
                    
                    # Add rows for top molecules
                    for i, data in enumerate(metric_data[:15]):  # Show top 15
                        html_content.append(
                            f'            <tr><td>{data["Molecular Formula"]}</td>'
                        )
                        
                        # Add rank for each network
                        for network in graph_dirs.keys():
                            rank_key = f'Rank in {network}'
                            rank = data[rank_key]
                            if rank is not None:
                                html_content.append(f'<td>#{int(rank)}</td>')
                            else:
                                html_content.append('<td>-</td>')
                        
                        html_content.append('</tr>')
                    
                    html_content.extend([
                        f'        </table>',
                        f'        <p>Full data available in <a href="common_{metric}_molecules.csv">CSV format</a></p>',
                        f'    </div>'
                    ])
            
            # Add cross-metric section
            if multi_metric_molecules:
                html_content.extend([
                    '    <div class="metric-section highlight">',
                    '        <h2>Molecules Common Across Multiple Centrality Metrics</h2>',
                    '        <p>These molecules appear as central according to multiple metrics in all analyzed networks.</p>'
                ])
                
                # Add image if it exists
                if (common_dir / "cross_metric_common_molecules.png").exists():
                    html_content.append(
                        '        <img src="cross_metric_common_molecules.png" alt="Cross-metric common molecules">'
                    )
                
                # Add table of cross-metric molecules
                html_content.extend([
                    '        <table>',
                    '            <tr><th>Formula</th><th>Metrics</th></tr>'
                ])
                
                # Sort by number of metrics
                sorted_multi_metrics = sorted(
                    multi_metric_molecules.items(),
                    key=lambda x: len(x[1]['metrics']),
                    reverse=True
                )
                
                for smile, data in sorted_multi_metrics:
                    metrics_str = ', '.join(m.replace('_', ' ').title() for m in data['metrics'])
                    html_content.append(
                        f'            <tr><td>{data["formula"]}</td><td>{metrics_str} ({len(data["metrics"])})</td></tr>'
                    )
                
                html_content.extend([
                    '        </table>',
                    '    </div>'
                ])
            
            # Close HTML
            html_content.extend([
                '    <p>Analysis generated on ' + datetime.now().strftime("%Y-%m-%d %H:%M:%S") + '</p>',
                '</body>',
                '</html>'
            ])
            
            # Write HTML file
            with open(html_file, 'w') as f:
                f.write('\n'.join(html_content))
                
            print(f"Saved interactive HTML analysis to {html_file}")
        except Exception as e:
            print(f"Error creating HTML analysis: {str(e)}")
            import traceback
            traceback.print_exc()
    
    return common_dir

def analyze_persistent_centrality(root_molecules, graphs_dir, timestamp):
    """
    Analyze persistence of central molecules across different initial conditions.
    This function identifies molecules that are consistently central across multiple
    reaction networks, indicating their fundamental importance in the reaction pathways.
    
    Args:
        root_molecules (list): List of dictionaries containing root molecule data
        graphs_dir (Path): Directory where individual graphs are stored
        timestamp (str): Timestamp string for consistent naming
        
    Returns:
        Path: Directory containing the persistent centrality analysis
    """
    print("\n=== Performing Persistent Topological Analysis ===")
    
    # Create directory for persistent analysis
    persistent_dir = graphs_dir / f"persistent_analysis_{timestamp}"
    persistent_dir.mkdir(exist_ok=True)
    
    # Define centrality measures to analyze
    centrality_metrics = [
        'degree_centrality',
        'betweenness_centrality',
        'closeness_centrality',
        'eigenvector_centrality',
        'pagerank'
    ]
    
    # Dictionary to store top molecules for each metric across all graphs
    # Structure: {metric_name: {molecule_smile: {'count': occurrence_count, 'total_rank': sum_of_ranks, 'graphs': [graph_names]}}}
    persistent_molecules = {metric: {} for metric in centrality_metrics}
    
    # Get all individual graph directories
    graph_dirs = {}
    for mol_data in root_molecules:
        mol_name = mol_data["name"]
        mol_dir = graphs_dir / f"{mol_name}_{timestamp}"
        if mol_dir.exists():
            graph_dirs[mol_name] = mol_dir
    
    if not graph_dirs:
        print("No individual graph directories found. Run with create_individual_graphs=True first.")
        return None
    
    print(f"Found {len(graph_dirs)} individual graph directories for analysis")
    
    # For each graph, collect top molecules by each centrality measure
    for mol_name, mol_dir in graph_dirs.items():
        print(f"\nAnalyzing centrality data from {mol_name}...")
        
        # Look for centrality report file
        centrality_dir = mol_dir / f"central_molecules_{mol_name}"
        if not centrality_dir.exists():
            centrality_dir = list(mol_dir.glob("central_molecules_*"))
            if not centrality_dir:
                print(f"No centrality data found for {mol_name}, skipping.")
                continue
            centrality_dir = centrality_dir[0]
        
        report_file = centrality_dir / "centrality_metrics_report.csv"
        if not report_file.exists():
            print(f"No centrality report file found for {mol_name}, skipping.")
            continue
        
        # Load centrality data
        try:
            centrality_data = pd.read_csv(report_file)
            
            # Process each metric
            for metric in centrality_metrics:
                # Filter data for this metric
                metric_data = centrality_data[centrality_data['Metric'] == metric]
                if metric_data.empty:
                    continue
                    
                # Get top N molecules for this metric
                top_count = 10  # Consider top 10 molecules
                top_molecules = metric_data.nsmallest(top_count, 'Rank')
                
                # Add to persistent molecules dict
                for _, row in top_molecules.iterrows():
                    smile = row['SMILES']
                    rank = row['Rank']
                    formula = row['Molecular Formula']
                    
                    if smile not in persistent_molecules[metric]:
                        persistent_molecules[metric][smile] = {
                            'count': 1,
                            'total_rank': rank,
                            'formula': formula,
                            'graphs': [mol_name],
                            'avg_value': row['Value'],
                            'sum_value': row['Value']
                        }
                    else:
                        persistent_molecules[metric][smile]['count'] += 1
                        persistent_molecules[metric][smile]['total_rank'] += rank
                        persistent_molecules[metric][smile]['graphs'].append(mol_name)
                        persistent_molecules[metric][smile]['sum_value'] += row['Value']
                        persistent_molecules[metric][smile]['avg_value'] = (
                            persistent_molecules[metric][smile]['sum_value'] / 
                            persistent_molecules[metric][smile]['count']
                        )
                        
        except Exception as e:
            print(f"Error processing centrality data for {mol_name}: {str(e)}")
    
    # Create comprehensive report of persistent molecules
    total_graphs = len(graph_dirs)
    persistence_report = []
    
    # Create visualizations and reports for each metric
    for metric in centrality_metrics:
        if not persistent_molecules[metric]:
            print(f"No data found for {metric}, skipping.")
            continue
            
        print(f"\nAnalyzing persistence for {metric}...")
        
        # Calculate persistence score (based on frequency and rank)
        for smile, data in persistent_molecules[metric].items():
            # Persistence score = frequency * (1 + 1/avg_rank)
            # This prioritizes molecules that appear frequently and with high ranks
            avg_rank = data['total_rank'] / data['count']
            frequency = data['count'] / total_graphs
            persistence_score = frequency * (1 + 1/avg_rank)
            
            persistent_molecules[metric][smile]['persistence_score'] = persistence_score
            persistent_molecules[metric][smile]['frequency'] = frequency
            persistent_molecules[metric][smile]['avg_rank'] = avg_rank
            
            # Add to overall report
            persistence_report.append({
                'Metric': metric,
                'SMILES': smile,
                'Molecular Formula': data['formula'],
                'Persistence Score': persistence_score,
                'Frequency': frequency,
                'Avg Rank': avg_rank,
                'Appearances': data['count'],
                'Total Graphs': total_graphs,
                'Graphs': ', '.join(data['graphs']),
                'Avg Value': data['avg_value']
            })
        
        # Sort molecules by persistence score
        sorted_molecules = sorted(
            persistent_molecules[metric].items(), 
            key=lambda x: x[1]['persistence_score'], 
            reverse=True
        )
        
        # Visualize top persistent molecules
        try:
            # Get top N persistent molecules
            top_count = min(9, len(sorted_molecules))
            top_persistent = sorted_molecules[:top_count]
            
            # Create RDKit molecule objects for visualization
            mols = []
            legends = []
            
            print(f"Top {len(top_persistent)} persistent molecules by {metric}:")
            for rank, (smile, data) in enumerate(top_persistent):
                try:
                    # Convert SMILES to RDKit molecule
                    mol = Chem.MolFromSmiles(smile)
                    if mol is None:
                        print(f"Could not parse SMILES: {smile}")
                        continue
                    
                    # Add to molecules list
                    mols.append(mol)
                    
                    # Create legend for this molecule
                    freq_percent = data['frequency'] * 100
                    legend = f"#{rank+1}: {data['formula']}\nFreq: {freq_percent:.0f}%\nScore: {data['persistence_score']:.2f}\nSMILES: {smile[:30]}"
                    legends.append(legend)
                    
                    # Print information
                    print(f"  Rank {rank+1}: {data['formula']} - Score: {data['persistence_score']:.2f} (Frequency: {freq_percent:.0f}%)")
                    
                except Exception as e:
                    print(f"Error processing molecule {smile}: {str(e)}")
                    continue
            
            if mols:
                # Create grid image of all top molecules
                img = Draw.MolsToGridImage(
                    mols,
                    molsPerRow=3,  # 3x3 grid
                    subImgSize=(300, 300),
                    legends=legends,
                    useSVG=False,
                    returnPNG=False
                )
                
                # Save the combined image
                img_file = persistent_dir / f"persistent_{metric}_top_{len(mols)}.png"
                img.save(str(img_file))
                print(f"Saved persistent {metric} visualization to {img_file}")
                
                # Create CSV with details
                csv_file = persistent_dir / f"persistent_{metric}_molecules.csv"
                report_data = [
                    {
                        'Rank': i+1,
                        'SMILES': smile,
                        'Molecular Formula': data['formula'],
                        'Persistence Score': data['persistence_score'],
                        'Frequency': data['frequency'],
                        'Avg Rank': data['avg_rank'],
                        'Appearances': data['count'],
                        'Total Graphs': total_graphs,
                        'Graphs': ', '.join(data['graphs']),
                        'Avg Value': data['avg_value']
                    }
                    for i, (smile, data) in enumerate(sorted_molecules)
                ]
                pd.DataFrame(report_data).to_csv(csv_file, index=False)
                print(f"Saved detailed {metric} persistence data to {csv_file}")
                
        except Exception as e:
            print(f"Error creating visualization for {metric}: {str(e)}")
    
    # Create overall report of all persistent molecules
    if persistence_report:
        overall_report_file = persistent_dir / "persistent_molecules_report.csv"
        pd.DataFrame(persistence_report).to_csv(overall_report_file, index=False)
        print(f"\nSaved overall persistence report to {overall_report_file}")

        # Create HTML report with visualizations
        html_file = persistent_dir / "persistent_analysis.html"
        try:
            html_content = [
                '<!DOCTYPE html>',
                '<html>',
                '<head>',
                '    <title>Persistent Topological Analysis</title>',
                '    <style>',
                '        body { font-family: Arial, sans-serif; margin: 20px; }',
                '        h1, h2 { color: #2c3e50; }',
                '        .metric-section { margin-bottom: 40px; }',
                '        img { max-width: 100%; border: 1px solid #ddd; }',
                '        table { border-collapse: collapse; width: 100%; margin-top: 20px; }',
                '        th, td { border: 1px solid #ddd; padding: 8px; text-align: left; }',
                '        th { background-color: #f2f2f2; }',
                '        .highlight { background-color: #ffffcc; }',
                '    </style>',
                '</head>',
                '<body>',
                f'    <h1>Persistent Topological Analysis</h1>',
                f'    <p>Analysis across {total_graphs} reaction networks: {", ".join(graph_dirs.keys())}</p>',
                '    <p>This analysis identifies molecules that are consistently central across multiple reaction networks.</p>'
            ]
            
            # Add section for each metric
            for metric in centrality_metrics:
                if not persistent_molecules[metric]:
                    continue
                    
                sorted_molecules = sorted(
                    persistent_molecules[metric].items(), 
                    key=lambda x: x[1]['persistence_score'], 
                    reverse=True
                )
                
                if not sorted_molecules:
                    continue
                
                img_path = f"persistent_{metric}_top_{min(9, len(sorted_molecules))}.png"
                if (persistent_dir / img_path).exists():
                    html_content.extend([
                        f'    <div class="metric-section">',
                        f'        <h2>{metric.replace("_", " ").title()} - Persistent Molecules</h2>',
                        f'        <img src="{img_path}" alt="Persistent {metric} molecules">',
                        f'        <h3>Persistence Rankings</h3>',
                        f'        <table>',
                        f'            <tr><th>Rank</th><th>Formula</th><th>Persistence Score</th><th>Frequency</th><th>Networks</th></tr>'
                    ])
                    
                    # Add table rows for top molecules
                    for i, (smile, data) in enumerate(sorted_molecules[:15]):  # Show top 15
                        freq_percent = data['frequency'] * 100
                        highlight = ' class="highlight"' if data['frequency'] == 1.0 else ''
                        html_content.append(
                            f'            <tr{highlight}><td>{i+1}</td>'
                            f'<td>{data["formula"]}</td>'
                            f'<td>{data["persistence_score"]:.2f}</td>'
                            f'<td>{freq_percent:.0f}%</td>'
                            f'<td>{data["count"]}/{total_graphs}</td></tr>'
                        )
                    
                    html_content.extend([
                        f'        </table>',
                        f'        <p>Full data available in <a href="persistent_{metric}_molecules.csv">CSV format</a></p>',
                        f'    </div>'
                    ])
            
            # Find molecules that appear in multiple metrics - do this BEFORE the HTML section
            cross_metric_molecules = {}
            for metric in centrality_metrics:
                for smile, data in persistent_molecules[metric].items():
                    if smile not in cross_metric_molecules:
                        cross_metric_molecules[smile] = {
                            'formula': data['formula'],
                            'metrics': [metric],
                            'total_score': data['persistence_score'],
                            'frequency': data['frequency']
                        }
                    else:
                        cross_metric_molecules[smile]['metrics'].append(metric)
                        cross_metric_molecules[smile]['total_score'] += data['persistence_score']
            
            # Add cross-metric analysis section
            html_content.extend([
                '    <div class="metric-section">',
                '        <h2>Cross-Metric Persistent Molecules</h2>',
                '        <p>Molecules that appear as highly central across multiple centrality metrics.</p>'
            ])
            
            # Filter for molecules that appear in multiple metrics
            multi_metric_molecules = {
                smile: data for smile, data in cross_metric_molecules.items() 
                if len(data['metrics']) > 1
            }
            
            if multi_metric_molecules:
                # Sort by number of metrics and then by total score
                sorted_multi_metrics = sorted(
                    multi_metric_molecules.items(),
                    key=lambda x: (len(x[1]['metrics']), x[1]['total_score']),
                    reverse=True
                )
                
                html_content.extend([
                    '        <table>',
                    '            <tr><th>Formula</th><th>Metrics</th><th>Total Score</th><th>Frequency</th></tr>'
                ])
                
                for smile, data in sorted_multi_metrics:
                    metrics_str = ', '.join(m.replace('_', ' ').title() for m in data['metrics'])
                    highlight = ' class="highlight"' if len(data['metrics']) >= 3 else ''
                    freq_percent = data['frequency'] * 100
                    
                    html_content.append(
                        f'            <tr{highlight}><td>{data["formula"]}</td>'
                        f'<td>{metrics_str} ({len(data["metrics"])})</td>'
                        f'<td>{data["total_score"]:.2f}</td>'
                        f'<td>{freq_percent:.0f}%</td></tr>'
                    )
                
                html_content.append('        </table>')
                
                # Create visualization of top cross-metric molecules
                try:
                    # Get top molecules that appear in at least 3 metrics
                    top_cross_metric = [(smile, data) for smile, data in sorted_multi_metrics 
                                      if len(data['metrics']) >= 3][:9]
                    
                    if top_cross_metric:
                        # Create molecule visualizations
                        cross_mols = []
                        cross_legends = []
                        
                        for i, (smile, data) in enumerate(top_cross_metric):
                            try:
                                mol = Chem.MolFromSmiles(smile)
                                if mol:
                                    cross_mols.append(mol)
                                    metrics_count = len(data['metrics'])
                                    legend = f"{data['formula']}\n{metrics_count} metrics\nScore: {data['total_score']:.2f}"
                                    cross_legends.append(legend)
                            except Exception as e:
                                print(f"Error creating visualization for {smile}: {e}")
                                continue
                        
                        if cross_mols:
                            img = Draw.MolsToGridImage(
                                cross_mols,
                                molsPerRow=3,
                                subImgSize=(300, 300),
                                legends=cross_legends,
                                useSVG=False,
                                returnPNG=False
                            )
                            
                            cross_img_file = "cross_metric_molecules.png"
                            img.save(str(persistent_dir / cross_img_file))
                            
                            html_content.extend([
                                f'        <h3>Top Multi-Metric Molecules</h3>',
                                f'        <img src="{cross_img_file}" alt="Cross-metric molecules">'
                            ])
                except Exception as e:
                    print(f"Error creating cross-metric visualization: {str(e)}")
                
            else:
                html_content.append('        <p>No molecules found in multiple centrality metrics.</p>')
                
            html_content.append('    </div>')
            
            # Close HTML
            html_content.extend([
                '    <p>Analysis generated on ' + datetime.now().strftime("%Y-%m-%d %H:%M:%S") + '</p>',
                '</body>',
                '</html>'
            ])
            
            # Write HTML file
            with open(html_file, 'w') as f:
                f.write('\n'.join(html_content))
                
            print(f"Saved interactive HTML analysis to {html_file}")
            
        except Exception as e:
            print(f"Error creating HTML analysis: {str(e)}")
            import traceback
            traceback.print_exc()
        
        # Save cross-metric data - using the previously defined cross_metric_molecules
        cross_metric_file = persistent_dir / "cross_metric_molecules.csv"
        cross_metric_data = []
        
        for smile, data in cross_metric_molecules.items():
            cross_metric_data.append({
                'SMILES': smile,
                'Molecular Formula': data['formula'],
                'Metrics Count': len(data['metrics']),
                'Metrics': ', '.join(data['metrics']),
                'Total Score': data['total_score'],
                'Frequency': data['frequency']
            })
        
        pd.DataFrame(cross_metric_data).to_csv(cross_metric_file, index=False)
        print(f"Saved cross-metric analysis to {cross_metric_file}")
    
    return persistent_dir

def analyze_cross_metric_centrality(mol_graph, mol_dir, mol_name):
    """
    Analyze molecules that appear as central across multiple centrality metrics
    within a single reaction network.
    
    Args:
        mol_graph (nx.Graph): The NetworkX graph for this molecule
        mol_dir (Path): Directory for this molecule's analysis outputs
        mol_name (str): Name of the root molecule
        
    Returns:
        Path: Directory containing the cross-metric analysis
    """
    print(f"\n=== Analyzing Cross-Metric Centrality for {mol_name} ===")
    
    # Create directory for cross-metric analysis
    cross_dir = mol_dir / f"cross_metric_{mol_name}"
    cross_dir.mkdir(exist_ok=True)
    
    # Define centrality measures to analyze
    centrality_metrics = [
        'degree_centrality',
        'betweenness_centrality',
        'closeness_centrality',
        'eigenvector_centrality',
        'pagerank'
    ]
    
    # Dict to store molecules by how many metrics they rank highly in
    # Structure: {smile: {'formula': formula, 'metrics': {metric: rank}}}
    cross_metric_molecules = {}
    
    # Consider top N molecules for each metric
    top_count = 15
    
    # For each centrality metric, get top molecules
    for metric in centrality_metrics:
        try:
            # Get centrality values from graph nodes
            centrality = nx.get_node_attributes(mol_graph, metric)
            
            if not centrality:
                print(f"No {metric} data found for {mol_name}")
                continue
                
            # Get top N molecules
            top_molecules = sorted(centrality.items(), key=lambda x: x[1], reverse=True)[:top_count]
            
            # Add to cross-metric dict
            for rank, (smile, value) in enumerate(top_molecules, 1):
                if smile not in cross_metric_molecules:
                    # Get molecule info
                    formula = mol_graph.nodes[smile]['molFormula']
                    
                    cross_metric_molecules[smile] = {
                        'formula': formula,
                        'metrics': {},
                        'smiles': smile
                    }
                    
                # Add this metric's rank
                cross_metric_molecules[smile]['metrics'][metric] = {
                    'rank': rank,
                    'value': value
                }
        except Exception as e:
            print(f"Error processing {metric} for {mol_name}: {str(e)}")
    
    # Calculate cross-metric statistics
    cross_metric_data = []
    
    for smile, data in cross_metric_molecules.items():
        metrics_count = len(data['metrics'])
        avg_rank = sum(metric_data['rank'] for metric_data in data['metrics'].values()) / metrics_count
        metrics_list = list(data['metrics'].keys())
        
        # Add to report data
        entry = {
            'SMILES': smile,
            'Molecular Formula': data['formula'],
            'Metrics Count': metrics_count,
            'Metrics': ', '.join(metrics_list),
            'Average Rank': avg_rank,
        }
        
        # Add individual metric ranks and values
        for metric in centrality_metrics:
            if metric in data['metrics']:
                entry[f'{metric}_rank'] = data['metrics'][metric]['rank']
                entry[f'{metric}_value'] = data['metrics'][metric]['value']
            else:
                entry[f'{metric}_rank'] = None
                entry[f'{metric}_value'] = None
                
        cross_metric_data.append(entry)
    
    # Sort by metric count (descending) and then by avg rank (ascending)
    cross_metric_data.sort(key=lambda x: (-x['Metrics Count'], x['Average Rank']))
    
    # Create CSV report
    csv_file = cross_dir / f"cross_metric_molecules_{mol_name}.csv"
    pd.DataFrame(cross_metric_data).to_csv(csv_file, index=False)
    print(f"Saved cross-metric molecules to {csv_file}")
    
    # Create visualization of top multi-metric molecules
    try:
        # Show molecules that appear in at least 3 metrics (up to 9)
        multi_metric_mols = [entry for entry in cross_metric_data if entry['Metrics Count'] >= 3]
        vis_count = min(9, len(multi_metric_mols))
        
        if vis_count > 0:
            # Create RDKit molecule objects
            mols = []
            legends = []
            
            for i, data in enumerate(multi_metric_mols[:vis_count]):
                try:
                    mol = Chem.MolFromSmiles(data['SMILES'])
                    if mol is None:
                        continue
                    
                    # Add to molecules list
                    mols.append(mol)
                    
                    # Create legend
                    metrics_str = ', '.join(m.replace('_', ' ').title() for m in data['Metrics'].split(', '))
                    legend = f"{data['Molecular Formula']}\n{data['Metrics Count']} metrics\nAvg Rank: {data['Average Rank']:.1f}"
                    legends.append(legend)
                    
                except Exception as e:
                    print(f"Error processing molecule {data['SMILES']}: {str(e)}")
                    continue
            
            if mols:
                # Create grid image
                img = Draw.MolsToGridImage(
                    mols,
                    molsPerRow=3,
                    subImgSize=(300, 300),
                    legends=legends,
                    useSVG=False,
                    returnPNG=False
                )
                
                # Save image
                img_file = cross_dir / f"cross_metric_molecules_{mol_name}.png"
                img.save(str(img_file))
                print(f"Saved visualization of cross-metric molecules to {img_file}")
        else:
            print(f"No molecules found in 3 or more metrics for {mol_name}")
            
        # Create HTML report with visualizations
        html_file = cross_dir / f"cross_metric_analysis_{mol_name}.html"
        
        html_content = [
            '<!DOCTYPE html>',
            '<html>',
            '<head>',
            f'    <title>Cross-Metric Centrality Analysis - {mol_name}</title>',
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
            f'    <h1>Cross-Metric Centrality Analysis for {mol_name}</h1>',
            '    <p>Molecules that appear as central across multiple centrality metrics.</p>'
        ]
        
        # Add visualization if available
        if (cross_dir / f"cross_metric_molecules_{mol_name}.png").exists():
            html_content.extend([
                '    <div class="section">',
                '        <h2>Top Multi-Metric Central Molecules</h2>',
                f'        <img src="cross_metric_molecules_{mol_name}.png" alt="Cross-metric molecules">',
                '    </div>'
            ])
        
        # Add table of molecules by metric count
        html_content.extend([
            '    <div class="section">',
            '        <h2>Molecules Ranked by Metric Coverage</h2>',
            '        <table>',
            '            <tr><th>Formula</th><th>Metrics Count</th><th>Metrics</th><th>Avg Rank</th></tr>'
        ])
        
        # Add rows for all molecules that appear in multiple metrics
        multi_metrics = [entry for entry in cross_metric_data if entry['Metrics Count'] > 1]
        for entry in multi_metrics[:20]:  # Show top 20
            metrics_str = entry['Metrics'].replace('_', ' ').replace('centrality', '').replace(', ', ', ')
            highlight = ' class="highlight"' if entry['Metrics Count'] >= 4 else ''
            
            html_content.append(
                f'            <tr{highlight}><td>{entry["Molecular Formula"]}</td>'
                f'<td>{entry["Metrics Count"]}</td>'
                f'<td>{metrics_str}</td>'
                f'<td>{entry["Average Rank"]:.1f}</td></tr>'
            )
        
        html_content.extend([
            '        </table>',
            '    </div>'
        ])
        
        # Add detailed table with rank in each metric
        html_content.extend([
            '    <div class="section">',
            '        <h2>Detailed Rankings by Metric</h2>',
            '        <table>',
            '            <tr><th>Formula</th>'
        ])
        
        # Add header for each metric
        for metric in centrality_metrics:
            html_content.append(f'<th>{metric.replace("_", " ").title()}</th>')
        
        html_content.append('</tr>')
        
        # Add rows for molecules in multiple metrics
        for entry in multi_metrics[:20]:  # Show top 20
            html_content.append(f'            <tr><td>{entry["Molecular Formula"]}</td>')
            
            # Add rank for each metric
            for metric in centrality_metrics:
                rank_key = f'{metric}_rank'
                rank = entry[rank_key]
                if rank is not None:
                    html_content.append(f'<td>#{int(rank)}</td>')
                else:
                    html_content.append('<td>-</td>')
            
            html_content.append('</tr>')
        
        html_content.extend([
            '        </table>',
            '    </div>'
        ])
        
        # Close HTML
        html_content.extend([
            '    <p>Analysis generated on ' + datetime.now().strftime("%Y-%m-%d %H:%M:%S") + '</p>',
            '</body>',
            '</html>'
        ])
        
        # Write HTML file
        with open(html_file, 'w') as f:
            f.write('\n'.join(html_content))
            
        print(f"Saved interactive HTML analysis to {html_file}")
        
    except Exception as e:
        print(f"Error creating visualizations: {str(e)}")
    
    return cross_dir

def analyze_persistent_centrality(root_molecules, graphs_dir, timestamp):
    """
    Analyze persistence of central molecules across different initial conditions.
    This function identifies molecules that are consistently central across multiple
    reaction networks, indicating their fundamental importance in the reaction pathways.
    
    Args:
        root_molecules (list): List of dictionaries containing root molecule data
        graphs_dir (Path): Directory where individual graphs are stored
        timestamp (str): Timestamp string for consistent naming
        
    Returns:
        Path: Directory containing the persistent centrality analysis
    """
    print("\n=== Performing Persistent Topological Analysis ===")
    
    # Create directory for persistent analysis
    persistent_dir = graphs_dir / f"persistent_analysis_{timestamp}"
    persistent_dir.mkdir(exist_ok=True)
    
    # Define centrality measures to analyze
    centrality_metrics = [
        'degree_centrality',
        'betweenness_centrality',
        'closeness_centrality',
        'eigenvector_centrality',
        'pagerank'
    ]
    
    # Dictionary to store top molecules for each metric across all graphs
    # Structure: {metric_name: {molecule_smile: {'count': occurrence_count, 'total_rank': sum_of_ranks, 'graphs': [graph_names]}}}
    persistent_molecules = {metric: {} for metric in centrality_metrics}
    
    # Get all individual graph directories
    graph_dirs = {}
    for mol_data in root_molecules:
        mol_name = mol_data["name"]
        mol_dir = graphs_dir / f"{mol_name}_{timestamp}"
        if mol_dir.exists():
            graph_dirs[mol_name] = mol_dir
    
    if not graph_dirs:
        print("No individual graph directories found. Run with create_individual_graphs=True first.")
        return None
    
    print(f"Found {len(graph_dirs)} individual graph directories for analysis")
    
    # For each graph, collect top molecules by each centrality measure
    for mol_name, mol_dir in graph_dirs.items():
        print(f"\nAnalyzing centrality data from {mol_name}...")
        
        # Look for centrality report file
        centrality_dir = mol_dir / f"central_molecules_{mol_name}"
        if not centrality_dir.exists():
            centrality_dir = list(mol_dir.glob("central_molecules_*"))
            if not centrality_dir:
                print(f"No centrality data found for {mol_name}, skipping.")
                continue
            centrality_dir = centrality_dir[0]
        
        report_file = centrality_dir / "centrality_metrics_report.csv"
        if not report_file.exists():
            print(f"No centrality report file found for {mol_name}, skipping.")
            continue
        
        # Load centrality data
        try:
            centrality_data = pd.read_csv(report_file)
            
            # Process each metric
            for metric in centrality_metrics:
                # Filter data for this metric
                metric_data = centrality_data[centrality_data['Metric'] == metric]
                if metric_data.empty:
                    continue
                    
                # Get top N molecules for this metric
                top_count = 10  # Consider top 10 molecules
                top_molecules = metric_data.nsmallest(top_count, 'Rank')
                
                # Add to persistent molecules dict
                for _, row in top_molecules.iterrows():
                    smile = row['SMILES']
                    rank = row['Rank']
                    formula = row['Molecular Formula']
                    
                    if smile not in persistent_molecules[metric]:
                        persistent_molecules[metric][smile] = {
                            'count': 1,
                            'total_rank': rank,
                            'formula': formula,
                            'graphs': [mol_name],
                            'avg_value': row['Value'],
                            'sum_value': row['Value']
                        }
                    else:
                        persistent_molecules[metric][smile]['count'] += 1
                        persistent_molecules[metric][smile]['total_rank'] += rank
                        persistent_molecules[metric][smile]['graphs'].append(mol_name)
                        persistent_molecules[metric][smile]['sum_value'] += row['Value']
                        persistent_molecules[metric][smile]['avg_value'] = (
                            persistent_molecules[metric][smile]['sum_value'] / 
                            persistent_molecules[metric][smile]['count']
                        )
                        
        except Exception as e:
            print(f"Error processing centrality data for {mol_name}: {str(e)}")
    
    # Create comprehensive report of persistent molecules
    total_graphs = len(graph_dirs)
    persistence_report = []
    
    # Create visualizations and reports for each metric
    for metric in centrality_metrics:
        if not persistent_molecules[metric]:
            print(f"No data found for {metric}, skipping.")
            continue
            
        print(f"\nAnalyzing persistence for {metric}...")
        
        # Calculate persistence score (based on frequency and rank)
        for smile, data in persistent_molecules[metric].items():
            # Persistence score = frequency * (1 + 1/avg_rank)
            # This prioritizes molecules that appear frequently and with high ranks
            avg_rank = data['total_rank'] / data['count']
            frequency = data['count'] / total_graphs
            persistence_score = frequency * (1 + 1/avg_rank)
            
            persistent_molecules[metric][smile]['persistence_score'] = persistence_score
            persistent_molecules[metric][smile]['frequency'] = frequency
            persistent_molecules[metric][smile]['avg_rank'] = avg_rank
            
            # Add to overall report
            persistence_report.append({
                'Metric': metric,
                'SMILES': smile,
                'Molecular Formula': data['formula'],
                'Persistence Score': persistence_score,
                'Frequency': frequency,
                'Avg Rank': avg_rank,
                'Appearances': data['count'],
                'Total Graphs': total_graphs,
                'Graphs': ', '.join(data['graphs']),
                'Avg Value': data['avg_value']
            })
        
        # Sort molecules by persistence score
        sorted_molecules = sorted(
            persistent_molecules[metric].items(), 
            key=lambda x: x[1]['persistence_score'], 
            reverse=True
        )
        
        # Visualize top persistent molecules
        try:
            # Get top N persistent molecules
            top_count = min(9, len(sorted_molecules))
            top_persistent = sorted_molecules[:top_count]
            
            # Create RDKit molecule objects for visualization
            mols = []
            legends = []
            
            print(f"Top {len(top_persistent)} persistent molecules by {metric}:")
            for rank, (smile, data) in enumerate(top_persistent):
                try:
                    # Convert SMILES to RDKit molecule
                    mol = Chem.MolFromSmiles(smile)
                    if mol is None:
                        print(f"Could not parse SMILES: {smile}")
                        continue
                    
                    # Add to molecules list
                    mols.append(mol)
                    
                    # Create legend for this molecule
                    freq_percent = data['frequency'] * 100
                    legend = f"#{rank+1}: {data['formula']}\nFreq: {freq_percent:.0f}%\nScore: {data['persistence_score']:.2f}\nSMILES: {smile[:30]}"
                    legends.append(legend)
                    
                    # Print information
                    print(f"  Rank {rank+1}: {data['formula']} - Score: {data['persistence_score']:.2f} (Frequency: {freq_percent:.0f}%)")
                    
                except Exception as e:
                    print(f"Error processing molecule {smile}: {str(e)}")
                    continue
            
            if mols:
                # Create grid image of all top molecules
                img = Draw.MolsToGridImage(
                    mols,
                    molsPerRow=3,  # 3x3 grid
                    subImgSize=(300, 300),
                    legends=legends,
                    useSVG=False,
                    returnPNG=False
                )
                
                # Save the combined image
                img_file = persistent_dir / f"persistent_{metric}_top_{len(mols)}.png"
                img.save(str(img_file))
                print(f"Saved persistent {metric} visualization to {img_file}")
                
                # Create CSV with details
                csv_file = persistent_dir / f"persistent_{metric}_molecules.csv"
                report_data = [
                    {
                        'Rank': i+1,
                        'SMILES': smile,
                        'Molecular Formula': data['formula'],
                        'Persistence Score': data['persistence_score'],
                        'Frequency': data['frequency'],
                        'Avg Rank': data['avg_rank'],
                        'Appearances': data['count'],
                        'Total Graphs': total_graphs,
                        'Graphs': ', '.join(data['graphs']),
                        'Avg Value': data['avg_value']
                    }
                    for i, (smile, data) in enumerate(sorted_molecules)
                ]
                pd.DataFrame(report_data).to_csv(csv_file, index=False)
                print(f"Saved detailed {metric} persistence data to {csv_file}")
                
        except Exception as e:
            print(f"Error creating visualization for {metric}: {str(e)}")
    
    # Create overall report of all persistent molecules
    if persistence_report:
        overall_report_file = persistent_dir / "persistent_molecules_report.csv"
        pd.DataFrame(persistence_report).to_csv(overall_report_file, index=False)
        print(f"\nSaved overall persistence report to {overall_report_file}")

        # Create HTML report with visualizations
        html_file = persistent_dir / "persistent_analysis.html"
        try:
            html_content = [
                '<!DOCTYPE html>',
                '<html>',
                '<head>',
                '    <title>Persistent Topological Analysis</title>',
                '    <style>',
                '        body { font-family: Arial, sans-serif; margin: 20px; }',
                '        h1, h2 { color: #2c3e50; }',
                '        .metric-section { margin-bottom: 40px; }',
                '        img { max-width: 100%; border: 1px solid #ddd; }',
                '        table { border-collapse: collapse; width: 100%; margin-top: 20px; }',
                '        th, td { border: 1px solid #ddd; padding: 8px; text-align: left; }',
                '        th { background-color: #f2f2f2; }',
                '        .highlight { background-color: #ffffcc; }',
                '    </style>',
                '</head>',
                '<body>',
                f'    <h1>Persistent Topological Analysis</h1>',
                f'    <p>Analysis across {total_graphs} reaction networks: {", ".join(graph_dirs.keys())}</p>',
                '    <p>This analysis identifies molecules that are consistently central across multiple reaction networks.</p>'
            ]
            
            # Add section for each metric
            for metric in centrality_metrics:
                if not persistent_molecules[metric]:
                    continue
                    
                sorted_molecules = sorted(
                    persistent_molecules[metric].items(), 
                    key=lambda x: x[1]['persistence_score'], 
                    reverse=True
                )
                
                if not sorted_molecules:
                    continue
                
                img_path = f"persistent_{metric}_top_{min(9, len(sorted_molecules))}.png"
                if (persistent_dir / img_path).exists():
                    html_content.extend([
                        f'    <div class="metric-section">',
                        f'        <h2>{metric.replace("_", " ").title()} - Persistent Molecules</h2>',
                        f'        <img src="{img_path}" alt="Persistent {metric} molecules">',
                        f'        <h3>Persistence Rankings</h3>',
                        f'        <table>',
                        f'            <tr><th>Rank</th><th>Formula</th><th>Persistence Score</th><th>Frequency</th><th>Networks</th></tr>'
                    ])
                    
                    # Add table rows for top molecules
                    for i, (smile, data) in enumerate(sorted_molecules[:15]):  # Show top 15
                        freq_percent = data['frequency'] * 100
                        highlight = ' class="highlight"' if data['frequency'] == 1.0 else ''
                        html_content.append(
                            f'            <tr{highlight}><td>{i+1}</td>'
                            f'<td>{data["formula"]}</td>'
                            f'<td>{data["persistence_score"]:.2f}</td>'
                            f'<td>{freq_percent:.0f}%</td>'
                            f'<td>{data["count"]}/{total_graphs}</td></tr>'
                        )
                    
                    html_content.extend([
                        f'        </table>',
                        f'        <p>Full data available in <a href="persistent_{metric}_molecules.csv">CSV format</a></p>',
                        f'    </div>'
                    ])
            
            # Find molecules that appear in multiple metrics - do this BEFORE the HTML section
            cross_metric_molecules = {}
            for metric in centrality_metrics:
                for smile, data in persistent_molecules[metric].items():
                    if smile not in cross_metric_molecules:
                        cross_metric_molecules[smile] = {
                            'formula': data['formula'],
                            'metrics': [metric],
                            'total_score': data['persistence_score'],
                            'frequency': data['frequency']
                        }
                    else:
                        cross_metric_molecules[smile]['metrics'].append(metric)
                        cross_metric_molecules[smile]['total_score'] += data['persistence_score']
            
            # Add cross-metric analysis section
            html_content.extend([
                '    <div class="metric-section">',
                '        <h2>Cross-Metric Persistent Molecules</h2>',
                '        <p>Molecules that appear as highly central across multiple centrality metrics.</p>'
            ])
            
            # Filter for molecules that appear in multiple metrics
            multi_metric_molecules = {
                smile: data for smile, data in cross_metric_molecules.items() 
                if len(data['metrics']) > 1
            }
            
            if multi_metric_molecules:
                # Sort by number of metrics and then by total score
                sorted_multi_metrics = sorted(
                    multi_metric_molecules.items(),
                    key=lambda x: (len(x[1]['metrics']), x[1]['total_score']),
                    reverse=True
                )
                
                html_content.extend([
                    '        <table>',
                    '            <tr><th>Formula</th><th>Metrics</th><th>Total Score</th><th>Frequency</th></tr>'
                ])
                
                for smile, data in sorted_multi_metrics:
                    metrics_str = ', '.join(m.replace('_', ' ').title() for m in data['metrics'])
                    highlight = ' class="highlight"' if len(data['metrics']) >= 3 else ''
                    freq_percent = data['frequency'] * 100
                    
                    html_content.append(
                        f'            <tr{highlight}><td>{data["formula"]}</td>'
                        f'<td>{metrics_str} ({len(data["metrics"])})</td>'
                        f'<td>{data["total_score"]:.2f}</td>'
                        f'<td>{freq_percent:.0f}%</td></tr>'
                    )
                
                html_content.append('        </table>')
                
                # Create visualization of top cross-metric molecules
                try:
                    # Get top molecules that appear in at least 3 metrics
                    top_cross_metric = [(smile, data) for smile, data in sorted_multi_metrics 
                                      if len(data['metrics']) >= 3][:9]
                    
                    if top_cross_metric:
                        # Create molecule visualizations
                        cross_mols = []
                        cross_legends = []
                        
                        for i, (smile, data) in enumerate(top_cross_metric):
                            try:
                                mol = Chem.MolFromSmiles(smile)
                                if mol:
                                    cross_mols.append(mol)
                                    metrics_count = len(data['metrics'])
                                    legend = f"{data['formula']}\n{metrics_count} metrics\nScore: {data['total_score']:.2f}"
                                    cross_legends.append(legend)
                            except Exception as e:
                                print(f"Error creating visualization for {smile}: {e}")
                                continue
                        
                        if cross_mols:
                            img = Draw.MolsToGridImage(
                                cross_mols,
                                molsPerRow=3,
                                subImgSize=(300, 300),
                                legends=cross_legends,
                                useSVG=False,
                                returnPNG=False
                            )
                            
                            cross_img_file = "cross_metric_molecules.png"
                            img.save(str(persistent_dir / cross_img_file))
                            
                            html_content.extend([
                                f'        <h3>Top Multi-Metric Molecules</h3>',
                                f'        <img src="{cross_img_file}" alt="Cross-metric molecules">'
                            ])
                except Exception as e:
                    print(f"Error creating cross-metric visualization: {str(e)}")
                
            else:
                html_content.append('        <p>No molecules found in multiple centrality metrics.</p>')
                
            html_content.append('    </div>')
            
            # Close HTML
            html_content.extend([
                '    <p>Analysis generated on ' + datetime.now().strftime("%Y-%m-%d %H:%M:%S") + '</p>',
                '</body>',
                '</html>'
            ])
            
            # Write HTML file
            with open(html_file, 'w') as f:
                f.write('\n'.join(html_content))
                
            print(f"Saved interactive HTML analysis to {html_file}")
            
        except Exception as e:
            print(f"Error creating HTML analysis: {str(e)}")
            import traceback
            traceback.print_exc()
        
        # Save cross-metric data - using the previously defined cross_metric_molecules
        cross_metric_file = persistent_dir / "cross_metric_molecules.csv"
        cross_metric_data = []
        
        for smile, data in cross_metric_molecules.items():
            cross_metric_data.append({
                'SMILES': smile,
                'Molecular Formula': data['formula'],
                'Metrics Count': len(data['metrics']),
                'Metrics': ', '.join(data['metrics']),
                'Total Score': data['total_score'],
                'Frequency': data['frequency']
            })
        
        pd.DataFrame(cross_metric_data).to_csv(cross_metric_file, index=False)
        print(f"Saved cross-metric analysis to {cross_metric_file}")
    
    return persistent_dir