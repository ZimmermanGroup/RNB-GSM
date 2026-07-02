"""
GraphVisualization.py

This module contains functions for creating bar graphs and visualizations
for reaction network analysis, specifically for centrality metrics and
molecular structure representations.

Author: Atmospheric Reactions Project
Date: November 2025
"""

import networkx as nx
import pandas as pd
from pathlib import Path
from typing import List, Dict, Any
import matplotlib.pyplot as plt
import matplotlib
matplotlib.use('Agg')  # Use non-interactive backend for saving figures
import numpy as np
from matplotlib.offsetbox import AnnotationBbox, OffsetImage
from rdkit import Chem
from rdkit.Chem import Draw, AllChem, Descriptors
from rdkit.Chem.rdMolDescriptors import CalcMolFormula
from PIL import Image
from io import BytesIO
import tempfile
import os

# Import standardized molecule renderer
from molecule_renderer import generate_molecule_image


def create_transparent_mol_image(smile: str):
    """
    Create a transparent publication-quality molecular structure image from a SMILES string.
    
    Uses the standardized molecule_renderer module for consistent, high-quality rendering.
    
    Args:
        smile (str): SMILES string of the molecule
        
    Returns:
        PIL.Image: Transparent image of the molecule, or None if failed
    """
    try:
        # Create a temporary file for the SVG
        with tempfile.NamedTemporaryFile(mode='w', suffix='.svg', delete=False) as tmp_file:
            tmp_path = tmp_file.name
        
        # Generate the molecule image using standardized renderer
        # This creates two SVG files: _transparent.svg and _white.svg
        result = generate_molecule_image(smile, tmp_path)
        
        if result is None:
            return None
        
        transparent_path, white_path = result
        
        # Try to load the transparent SVG and convert to PIL Image
        # For matplotlib compatibility, we need to convert SVG to PNG
        try:
            import cairosvg
            
            # Convert SVG to PNG bytes
            png_bytes = cairosvg.svg2png(url=transparent_path, output_width=800, output_height=800)
            
            # Convert to PIL Image with RGBA mode
            img = Image.open(BytesIO(png_bytes)).convert("RGBA")
            
        except ImportError:
            # If cairosvg is not available, use RDKit to render directly
            # This is a fallback - for best quality, install cairosvg: pip install cairosvg
            mol = Chem.MolFromSmiles(smile)
            if mol is None:
                return None
            
            AllChem.Compute2DCoords(mol)
            
            # Use RDKit's MolDraw2DCairo for PNG generation
            from rdkit.Chem import Draw
            drawer = Draw.rdMolDraw2D.MolDraw2DCairo(800, 800)
            drawer.drawOptions().addAtomIndices = False
            drawer.drawOptions().addBondIndices = False
            drawer.drawOptions().bondLineWidth = 2.5
            drawer.drawOptions().minFontSize = 35
            drawer.drawOptions().maxFontSize = 35
            drawer.DrawMolecule(mol)
            drawer.FinishDrawing()
            
            # Get PNG bytes and convert to PIL Image
            png_bytes = drawer.GetDrawingText()
            img = Image.open(BytesIO(png_bytes)).convert("RGBA")
            
            # Make white background transparent
            datas = img.getdata()
            newData = []
            for item in datas:
                if item[0] > 240 and item[1] > 240 and item[2] > 240:
                    newData.append((255, 255, 255, 0))
                else:
                    newData.append(item)
            img.putdata(newData)
        
        # Clean up temporary files
        try:
            os.unlink(tmp_path)
            os.unlink(transparent_path)
            os.unlink(white_path)
        except:
            pass
        
        return img
    except Exception as e:
        print(f"  ⚠️  Error creating transparent image: {e}")
        import traceback
        traceback.print_exc()
        return None


def create_high_quality_molecule_images(molecules_data_list, output_dir, metric_name, comparison_name):
    """
    Create high-quality individual images of molecules with visible hydrogens.
    
    Args:
        molecules_data_list: List of dictionaries containing molecule data for each graph
                            Each dict should have 'name', 'data' (molecule info dict)
        output_dir: Directory to save individual molecule images
        metric_name: Name of the metric being visualized (e.g., 'Out-Degree', 'Betweenness')
        comparison_name: Name for the comparison (e.g., 'iso_vs_n_pentane')
    """
    print(f"\nCreating high-quality individual molecule images for {metric_name}...")
    
    # Create subdirectory for molecule images
    images_dir = output_dir / f"{metric_name.lower()}_molecule_images_{comparison_name}"
    images_dir.mkdir(exist_ok=True)
    
    # Process each graph's data
    for graph_idx, mol_data_dict in enumerate(molecules_data_list):
        graph_name = mol_data_dict.get('name', f'Graph {graph_idx}')
        data = mol_data_dict.get('data', {})
        
        print(f"\n  Processing {graph_name}...")
        
        for mol_formula, mol_info in data.items():
            smile = mol_info.get('smile', '')
            iteration = mol_info.get('iteration', 0)
            
            if not smile:
                continue
            
            try:
                # Create filename with formula, iteration, and graph name
                safe_formula = mol_formula.replace('/', '_').replace('\\', '_')
                safe_graph = graph_name.replace(' ', '_').replace('/', '_')
                filename = f"{safe_formula}_iter{iteration}_{safe_graph}.svg"
                output_path = images_dir / filename
                
                # Use standardized renderer - generates both transparent and white background
                result = generate_molecule_image(smile, output_path)
                
                if result:
                    transparent_path, white_path = result
                    # Keep the white background version as the main output
                    print(f"    ✓ Saved: {filename.replace('.svg', '_white.svg')}")
                else:
                    print(f"    ✗ Failed to create image for {mol_formula}")
                
            except Exception as e:
                print(f"    ✗ Error creating image for {mol_formula}: {e}")
                continue
    
    print(f"\n✓ All molecule images saved to: {images_dir}")
    return images_dir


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
    
    # Create subdirectory for degree centrality outputs
    degree_dir = output_dir / "degree_centrality"
    degree_dir.mkdir(exist_ok=True)
    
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
        
        # Create bar chart with more opaque pastel colors that complement red/black molecular images
        bars = ax.bar(ranks, connections, color='#B3D9E8', alpha=1.0, edgecolor='#4A90A4', linewidth=2)
        
        # Overlay molecular structures on each bar
        for i, mol_data in enumerate(molecule_data):
            smile = mol_data['smile']
            formula = mol_data['formula']
            rank = i + 1
            bar = bars[i]
            
            # Create transparent molecular image
            img = create_transparent_mol_image(smile)
            if img is None:
                continue
            
            try:
                # Create OffsetImage and add it to the bar
                imagebox = OffsetImage(img, zoom=0.25, alpha=1.0)
                
                # Position the image at the center of the bar
                x_pos = bar.get_x() + bar.get_width() / 2.0
                y_pos = bar.get_height() / 2.0  # Center vertically on the bar
                
                ab = AnnotationBbox(imagebox, (x_pos, y_pos),
                                   frameon=False, box_alignment=(0.5, 0.5))
                ax.add_artist(ab)
                
            except Exception as e:
                print(f"  ⚠️  Could not overlay molecule for rank {rank}: {e}")
                continue
        
        # Customize the plot
        ax.set_xlabel('Rank', fontsize=16, fontweight='bold')
        ax.set_ylabel('Total Number of Connections', fontsize=16, fontweight='bold')
        ax.set_title(f'Top {top_n} Molecules by Degree Centrality - {graph_name}\nTotal Number of Connections', 
                     fontsize=18, fontweight='bold', pad=20)
        
        # Set x-axis labels with molecular formulas at bottom
        ax.set_xticks(ranks)
        formulas = [d['formula'] for d in molecule_data]
        ax.set_xticklabels(formulas, fontsize=11, rotation=45, ha='right',
                          bbox=dict(boxstyle='round,pad=0.3', facecolor='white', 
                                   alpha=0.7, edgecolor='none'))
        
        # Add value labels on top of bars with larger font
        for rank, bar, count in zip(ranks, bars, connections):
            height = bar.get_height()
            ax.text(bar.get_x() + bar.get_width()/2., height,
                   f'{count:.1f}',
                   ha='center', va='bottom', fontsize=14, fontweight='bold')
        
        # Add grid for better readability
        ax.grid(axis='y', alpha=0.3, linestyle='--')
        ax.set_axisbelow(True)
        
        # Adjust layout to prevent label cutoff
        plt.tight_layout()
        
        # Save the figure
        output_file = degree_dir / f"degree_centrality_connections_{graph_name}.png"
        plt.savefig(output_file, dpi=300, bbox_inches='tight')
        print(f"Saved bar graph to {output_file}")
        
        # Also save as SVG for vector graphics
        svg_file = degree_dir / f"degree_centrality_connections_{graph_name}.svg"
        plt.savefig(svg_file, format='svg', bbox_inches='tight')
        print(f"Saved SVG version to {svg_file}")
        
        plt.close()
        
        # Save data to CSV
        df = pd.DataFrame(molecule_data)
        csv_file = degree_dir / f"degree_centrality_connections_{graph_name}.csv"
        df.to_csv(csv_file, index=False)
        print(f"Saved connection data to {csv_file}")
        
        # Generate transparent molecule images
        print(f"\nGenerating transparent molecule images...")
        generate_transparent_molecule_images(molecule_data, degree_dir, graph_name)
        
        # Create molecule grid visualization (all molecules in one image)
        print(f"\nCreating degree centrality molecule grid visualization...")
        create_degree_centrality_molecule_grid(G, degree_dir, graph_name, top_n=min(top_n, 9))
        
        return molecule_data
        
        return molecule_data
        
    except Exception as e:
        print(f"Error creating degree centrality connections bar graph: {e}")
        import traceback
        traceback.print_exc()
        return None


def generate_transparent_molecule_images(molecule_data: List[Dict], output_dir: Path, graph_name: str):
    """
    Generate transparent SVG images for top central molecules using standardized renderer.
    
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
                # Use standardized renderer
                filename = f"rank{rank}_{formula.replace('/', '_')}_{graph_name}.svg"
                output_path = images_dir / filename
                
                result = generate_molecule_image(smile, output_path)
                
                if result:
                    transparent_path, white_path = result
                    # We want the transparent version for this function
                    print(f"  ✓ Rank {rank}: {formula} saved (transparent and white versions)")
                else:
                    print(f"  ⚠️  Could not generate image for rank {rank}: {smile[:50]}...")
                
            except Exception as e:
                print(f"  ✗ Error generating image for rank {rank} ({formula}): {e}")
                continue
        
        print(f"\n✓ Transparent molecule images (SVG) saved to {images_dir}")
        
    except Exception as e:
        print(f"Error generating transparent molecule images: {e}")
        import traceback
        traceback.print_exc()


def _get_simplified_legend_label(graph_name: str, all_graph_names: list) -> str:
    """
    Intelligently determine the legend label based on what's being compared.
    
    - If comparing same molecule with different radicals -> show radical type
    - If comparing different molecules with same radical -> show molecule type
    
    Args:
        graph_name: The current graph name
        all_graph_names: List of all graph names being compared
    
    Returns:
        Simplified legend label
    """
    # Detect radical types in all graphs
    has_cl = any('Cl-graph' in name or 'Cl-radical' in name or 'Cl_graph' in name for name in all_graph_names)
    has_oh = any('OH-graph' in name or 'OH-radical' in name or 'OH_graph' in name for name in all_graph_names)
    
    # Detect molecule types in all graphs
    has_npentane = any('n-Pentane' in name or 'n-pentane' in name for name in all_graph_names)
    has_isopentane = any('isopentane' in name or 'iso-pentane' in name or 'iso-Pentane' in name for name in all_graph_names)
    
    # Determine what we're comparing
    comparing_radicals = has_cl and has_oh  # Different radicals
    comparing_molecules = has_npentane and has_isopentane  # Different molecules
    
    # Priority logic:
    # 1. If comparing different molecules (n-pentane vs iso-pentane), show molecule type
    # 2. If comparing different radicals (Cl vs OH), show radical type
    # 3. Otherwise, use original name
    
    if comparing_molecules:
        # Show molecule type
        if 'n-Pentane' in graph_name or 'n-pentane' in graph_name:
            return 'n-pentane'
        elif 'isopentane' in graph_name or 'iso-pentane' in graph_name or 'iso-Pentane' in graph_name:
            return 'iso-pentane'
    
    if comparing_radicals:
        # Show radical type
        if 'Cl-graph' in graph_name or 'Cl-radical' in graph_name or 'Cl_graph' in graph_name:
            return 'Cl-radical'
        elif 'OH-graph' in graph_name or 'OH-radical' in graph_name or 'OH_graph' in graph_name:
            return 'OH-radical'
    
    # Fallback: try to simplify anyway
    if 'Cl-graph' in graph_name or 'Cl-radical' in graph_name or 'Cl_graph' in graph_name:
        return 'Cl-radical'
    elif 'OH-graph' in graph_name or 'OH-radical' in graph_name or 'OH_graph' in graph_name:
        return 'OH-radical'
    elif 'n-Pentane' in graph_name or 'n-pentane' in graph_name:
        return 'n-pentane'
    elif 'isopentane' in graph_name or 'iso-pentane' in graph_name or 'iso-Pentane' in graph_name:
        return 'iso-pentane'
    
    return graph_name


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
        
        # More opaque pastel colors that complement red/black molecular images
        pastel_colors = ['#B3D9E8', '#D4E8B3', '#FFE4B3', '#FFB3D9', '#E8B3FF', '#B3FFE4']
        edge_colors = ['#4A90A4', '#6B9B4D', '#CC8844', '#CC6688', '#9966CC', '#44CCAA']
        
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
            
            # Get simplified legend label based on what's being compared
            legend_label = _get_simplified_legend_label(graph_name, list(graphs_data.keys()))
            
            # Create bars with pastel colors (fully opaque)
            bars = ax.bar(positions, connections, bar_width, 
                         label=legend_label, 
                         color=pastel_colors[i % len(pastel_colors)], 
                         alpha=1.0, 
                         edgecolor=edge_colors[i % len(edge_colors)], 
                         linewidth=2)
            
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
        ax.set_xlabel('Rank', fontsize=16, fontweight='bold')
        ax.set_ylabel('Total VOC Connections', fontsize=16, fontweight='bold')
        ax.set_title(f'Top {top_n} Molecules by Degree Centrality - Comparison\nTotal VOC Connections Across Networks', 
                     fontsize=18, fontweight='bold', pad=20)
        
        # Set x-axis labels with rank numbers (just 1, 2, 3, 4, 5)
        ax.set_xticks(x_positions)
        ax.set_xticklabels([f'{i+1}' for i in x_positions], fontsize=14, fontweight='bold')
        
        # Increase y-axis tick label font size and make bold
        ax.tick_params(axis='y', labelsize=14)
        for label in ax.get_yticklabels():
            label.set_fontweight('bold')
        
        # Set Y-axis to show only integers
        ax.yaxis.set_major_locator(plt.MaxNLocator(integer=True))
        
        # Add legend
        ax.legend(loc='upper right', fontsize=12, framealpha=0.9)
        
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


def create_in_degree_bar_graph(G: nx.DiGraph, output_dir: Path, graph_name: str, top_n: int = 5):
    """
    Create a bar graph showing the top molecules by in-degree (number of incoming reactions/pathways).
    
    Args:
        G (nx.DiGraph): The NetworkX directed graph
        output_dir (Path): Directory to save the output
        graph_name (str): Name of the graph (for labeling)
        top_n (int): Number of top molecules to display (default: 5)
        
    Returns:
        list[dict]: List of molecule data for comparison graphs
    """
    print(f"\nCreating in-degree bar graph for {graph_name} (top {top_n})...")
    
    # Create subdirectory for in-degree outputs
    in_degree_dir = output_dir / "in_degree"
    in_degree_dir.mkdir(exist_ok=True)
    
    try:
        # Get in-degree for all nodes
        in_degrees = dict(G.in_degree())
        
        if not in_degrees:
            print("No in-degree data found in graph.")
            return None
        
        # Get top N molecules by in-degree
        top_molecules = sorted(in_degrees.items(), key=lambda x: x[1], reverse=True)[:top_n]
        
        # Collect molecule data
        molecule_data = []
        for smile, in_deg in top_molecules:
            mol_formula = G.nodes[smile].get('molFormula', 'Unknown')
            iteration = G.nodes[smile].get('iteration', 'Unknown')
            out_deg = G.out_degree(smile)
            total_deg = in_deg + out_deg
            
            molecule_data.append({
                'smile': smile,
                'formula': mol_formula,
                'in_degree': in_deg,
                'out_degree': out_deg,
                'total_degree': total_deg,
                'iteration': iteration,
                'graph_name': graph_name
            })
            
            print(f"  {mol_formula}: {in_deg} incoming pathways (out: {out_deg}, total: {total_deg})")
        
        # Create the bar graph
        fig, ax = plt.subplots(figsize=(12, 8))
        
        # Prepare data for plotting
        ranks = list(range(1, len(molecule_data) + 1))
        in_degrees_list = [d['in_degree'] for d in molecule_data]
        
        # Create bar chart with more opaque pastel colors that complement red/black molecular images
        bars = ax.bar(ranks, in_degrees_list, color='#D4E8B3', alpha=1.0, edgecolor='#6B9B4D', linewidth=2)
        
        # Overlay molecular structures on each bar
        for i, mol_data in enumerate(molecule_data):
            smile = mol_data['smile']
            formula = mol_data['formula']
            rank = i + 1
            bar = bars[i]
            
            # Create transparent molecular image
            img = create_transparent_mol_image(smile)
            if img is None:
                continue
            
            try:
                # Create OffsetImage and add it to the bar
                imagebox = OffsetImage(img, zoom=0.25, alpha=1.0)
                
                # Position the image at the center of the bar
                x_pos = bar.get_x() + bar.get_width() / 2.0
                y_pos = bar.get_height() / 2.0  # Center vertically on the bar
                
                ab = AnnotationBbox(imagebox, (x_pos, y_pos),
                                   frameon=False, box_alignment=(0.5, 0.5))
                ax.add_artist(ab)
                
            except Exception as e:
                print(f"  ⚠️  Could not overlay molecule for rank {rank}: {e}")
                continue
        
        # Customize the plot
        ax.set_xlabel('Rank', fontsize=16, fontweight='bold')
        ax.set_ylabel('Number of Incoming Pathways', fontsize=16, fontweight='bold')
        ax.set_title(f'Top {top_n} Molecules by In-Degree - {graph_name}\nNumber of Incoming Reaction Pathways', 
                     fontsize=18, fontweight='bold', pad=20)
        
        # Set x-axis labels with molecular formulas at bottom
        ax.set_xticks(ranks)
        formulas = [d['formula'] for d in molecule_data]
        ax.set_xticklabels(formulas, fontsize=11, rotation=45, ha='right',
                          bbox=dict(boxstyle='round,pad=0.3', facecolor='white', 
                                   alpha=0.7, edgecolor='none'))
        
        # Add value labels on bars with larger font
        for rank, bar, deg in zip(ranks, bars, in_degrees_list):
            height = bar.get_height()
            ax.text(bar.get_x() + bar.get_width()/2., height,
                   f'{deg}',
                   ha='center', va='bottom', fontsize=14, fontweight='bold')
        
        # Add grid
        ax.grid(axis='y', alpha=0.3, linestyle='--')
        ax.set_axisbelow(True)
        
        # Set x-axis labels
        ax.set_xticks(ranks)
        ax.set_xticklabels(ranks, fontsize=12)
        
        # Add value labels on bars
        for rank, bar, deg in zip(ranks, bars, in_degrees_list):
            height = bar.get_height()
            ax.text(bar.get_x() + bar.get_width()/2., height,
                   f'{deg}',
                   ha='center', va='bottom', fontsize=11, fontweight='bold')
        
        # Add grid
        ax.grid(axis='y', alpha=0.3, linestyle='--')
        ax.set_axisbelow(True)
        
        plt.tight_layout()
        
        # Save the figure
        output_file = in_degree_dir / f"in_degree_{graph_name}.png"
        plt.savefig(output_file, dpi=300, bbox_inches='tight')
        print(f"Saved in-degree bar graph to {output_file}")
        
        # Save as SVG
        svg_file = in_degree_dir / f"in_degree_{graph_name}.svg"
        plt.savefig(svg_file, format='svg', bbox_inches='tight')
        print(f"Saved SVG version to {svg_file}")
        
        plt.close()
        
        # Save data to CSV
        df = pd.DataFrame(molecule_data)
        csv_file = in_degree_dir / f"in_degree_{graph_name}.csv"
        df.to_csv(csv_file, index=False)
        print(f"Saved in-degree data to {csv_file}")
        
        # Generate transparent molecule images
        print(f"\nGenerating transparent molecule images for in-degree analysis...")
        generate_transparent_molecule_images(molecule_data, in_degree_dir, f"{graph_name}_in_degree")
        
        # Create molecule grid visualization (all molecules in one image)
        print(f"\nCreating in-degree molecule grid visualization...")
        create_in_degree_molecule_grid(G, in_degree_dir, graph_name, top_n=min(top_n, 9))
        
        return molecule_data
        
    except Exception as e:
        print(f"Error creating in-degree bar graph: {e}")
        import traceback
        traceback.print_exc()
        return None


def create_out_degree_bar_graph(G: nx.DiGraph, output_dir: Path, graph_name: str, top_n: int = 5):
    """
    Create a bar graph showing the top molecules by out-degree (number of outgoing reactions/products).
    
    Args:
        G (nx.DiGraph): The NetworkX directed graph
        output_dir (Path): Directory to save the output
        graph_name (str): Name of the graph (for labeling)
        top_n (int): Number of top molecules to display (default: 5)
        
    Returns:
        list[dict]: List of molecule data for comparison graphs
    """
    print(f"\nCreating out-degree bar graph for {graph_name} (top {top_n})...")
    
    # Create subdirectory for out-degree outputs
    out_degree_dir = output_dir / "out_degree"
    out_degree_dir.mkdir(exist_ok=True)
    
    try:
        # Get out-degree for all nodes
        out_degrees = dict(G.out_degree())
        
        if not out_degrees:
            print("No out-degree data found in graph.")
            return None
        
        # Get top N molecules by out-degree
        top_molecules = sorted(out_degrees.items(), key=lambda x: x[1], reverse=True)[:top_n]
        
        # Collect molecule data
        molecule_data = []
        for smile, out_deg in top_molecules:
            mol_formula = G.nodes[smile].get('molFormula', 'Unknown')
            iteration = G.nodes[smile].get('iteration', 'Unknown')
            in_deg = G.in_degree(smile)
            total_deg = in_deg + out_deg
            
            molecule_data.append({
                'smile': smile,
                'formula': mol_formula,
                'in_degree': in_deg,
                'out_degree': out_deg,
                'total_degree': total_deg,
                'iteration': iteration,
                'graph_name': graph_name
            })
            
            print(f"  {mol_formula}: {out_deg} outgoing products (in: {in_deg}, total: {total_deg})")
        
        # Create the bar graph (standardized size)
        fig, ax = plt.subplots(figsize=(14, 10))
        
        # Prepare data for plotting
        ranks = list(range(1, len(molecule_data) + 1))
        out_degrees_list = [d['out_degree'] for d in molecule_data]
        
        # Create bar chart with more opaque pastel colors that complement red/black molecular images
        bars = ax.bar(ranks, out_degrees_list, color='#FFE4B3', alpha=1.0, edgecolor='#CC8844', linewidth=2.5)
        
        # Overlay molecular structures on each bar
        for i, mol_data in enumerate(molecule_data):
            smile = mol_data['smile']
            formula = mol_data['formula']
            rank = i + 1
            bar = bars[i]
            
            # Create transparent molecular image
            img = create_transparent_mol_image(smile)
            if img is None:
                continue
            
            try:
                # Create OffsetImage and add it to the bar
                imagebox = OffsetImage(img, zoom=0.25, alpha=1.0)
                
                # Position the image at the center of the bar
                x_pos = bar.get_x() + bar.get_width() / 2.0
                y_pos = bar.get_height() / 2.0  # Center vertically on the bar
                
                ab = AnnotationBbox(imagebox, (x_pos, y_pos),
                                   frameon=False, box_alignment=(0.5, 0.5))
                ax.add_artist(ab)
                
            except Exception as e:
                print(f"  ⚠️  Could not overlay molecule for rank {rank}: {e}")
                continue
        
        # Customize the plot (standardized fonts)
        ax.set_xlabel('Rank', fontsize=18, fontweight='bold')
        ax.set_ylabel('Number of Outgoing Products', fontsize=18, fontweight='bold')
        ax.set_title(f'Top {top_n} Molecules by Out-Degree - {graph_name}\nNumber of Outgoing Reaction Products', 
                     fontsize=20, fontweight='bold', pad=20)
        
        # Set x-axis labels with molecular formulas at bottom
        ax.set_xticks(ranks)
        formulas = [d['formula'] for d in molecule_data]
        ax.set_xticklabels(formulas, fontsize=12, rotation=45, ha='right',
                          bbox=dict(boxstyle='round,pad=0.3', facecolor='white', 
                                   alpha=0.7, edgecolor='none'))
        
        # Set y-axis tick label size
        ax.tick_params(axis='y', labelsize=16)
        
        # Add value labels on bars with larger font
        for rank, bar, deg in zip(ranks, bars, out_degrees_list):
            height = bar.get_height()
            ax.text(bar.get_x() + bar.get_width()/2., height,
                   f'{deg}',
                   ha='center', va='bottom', fontsize=16, fontweight='bold')
        
        # Add grid
        ax.grid(axis='y', alpha=0.3, linestyle='--')
        ax.set_axisbelow(True)
        
        # Add grid
        ax.grid(axis='y', alpha=0.3, linestyle='--')
        ax.set_axisbelow(True)
        
        plt.tight_layout()
        
        # Save the figure
        output_file = out_degree_dir / f"out_degree_{graph_name}.png"
        plt.savefig(output_file, dpi=300, bbox_inches='tight')
        print(f"Saved out-degree bar graph to {output_file}")
        
        # Save as SVG
        svg_file = out_degree_dir / f"out_degree_{graph_name}.svg"
        plt.savefig(svg_file, format='svg', bbox_inches='tight')
        print(f"Saved SVG version to {svg_file}")
        
        plt.close()
        
        # Save data to CSV
        df = pd.DataFrame(molecule_data)
        csv_file = out_degree_dir / f"out_degree_{graph_name}.csv"
        df.to_csv(csv_file, index=False)
        print(f"Saved out-degree data to {csv_file}")
        
        # Generate transparent molecule images
        print(f"\nGenerating transparent molecule images for out-degree analysis...")
        generate_transparent_molecule_images(molecule_data, out_degree_dir, f"{graph_name}_out_degree")
        
        # Create molecule grid visualization (all molecules in one image)
        print(f"\nCreating out-degree molecule grid visualization...")
        create_out_degree_molecule_grid(G, out_degree_dir, graph_name, top_n=min(top_n, 9))
        
        return molecule_data
        
        return molecule_data
        
    except Exception as e:
        print(f"Error creating out-degree bar graph: {e}")
        import traceback
        traceback.print_exc()
        return None


def create_in_degree_comparison(graphs_data: Dict[str, List[Dict]], output_dir: Path, top_n: int = 5):
    """
    Create a combined bar graph comparing top in-degree molecules across multiple extracted graphs.
    
    Args:
        graphs_data (Dict[str, List[Dict]]): Dictionary mapping graph names to their molecule data
        output_dir (Path): Directory to save the output
        top_n (int): Number of top molecules to display per graph (default: 5)
    """
    print(f"\nCreating combined in-degree comparison graph...")
    
    try:
        if not graphs_data or len(graphs_data) == 0:
            print("No graph data provided for comparison.")
            return None
        
        graph_names = list(graphs_data.keys())
        num_graphs = len(graph_names)
        
        fig, ax = plt.subplots(figsize=(14, 8))
        
        x_positions = range(top_n)
        bar_width = 0.8 / num_graphs
        
        # More opaque pastel colors that complement red/black molecular images
        pastel_colors = ['#B3D9E8', '#D4E8B3', '#FFE4B3', '#FFB3D9', '#E8B3FF', '#B3FFE4']
        edge_colors = ['#4A90A4', '#6B9B4D', '#CC8844', '#CC6688', '#9966CC', '#44CCAA']
        
        all_data = []
        for i, (graph_name, molecule_data) in enumerate(graphs_data.items()):
            top_molecules = molecule_data[:top_n]
            in_degrees = [d['in_degree'] for d in top_molecules]
            
            positions = [x + (i - num_graphs/2 + 0.5) * bar_width for x in x_positions]
            
            # Get simplified legend label based on what's being compared
            legend_label = _get_simplified_legend_label(graph_name, list(graphs_data.keys()))
            
            bars = ax.bar(positions, in_degrees, bar_width, 
                         label=legend_label, 
                         color=pastel_colors[i % len(pastel_colors)], 
                         alpha=1.0, 
                         edgecolor=edge_colors[i % len(edge_colors)], 
                         linewidth=2)
            
            for j, mol_data in enumerate(top_molecules):
                all_data.append({
                    'graph': graph_name,
                    'rank': j + 1,
                    'formula': mol_data['formula'],
                    'smile': mol_data['smile'],
                    'in_degree': mol_data['in_degree'],
                    'out_degree': mol_data['out_degree'],
                    'total_degree': mol_data['total_degree'],
                    'iteration': mol_data['iteration']
                })
        
        ax.set_xlabel('Rank', fontsize=16, fontweight='bold')
        ax.set_ylabel('Number of Reactants', fontsize=16, fontweight='bold')
        ax.set_title(f'Top {top_n} Molecules by In-Degree - Comparison\nIncoming Reaction Pathways Across Networks', 
                     fontsize=18, fontweight='bold', pad=20)
        
        # Set x-axis labels with rank numbers (just 1, 2, 3, 4, 5)
        ax.set_xticks(x_positions)
        ax.set_xticklabels([f'{i+1}' for i in x_positions], fontsize=14, fontweight='bold')
        
        # Increase y-axis tick label font size and make bold
        ax.tick_params(axis='y', labelsize=14)
        for label in ax.get_yticklabels():
            label.set_fontweight('bold')
        
        # Set Y-axis to show only integers
        ax.yaxis.set_major_locator(plt.MaxNLocator(integer=True))
        
        ax.legend(loc='upper right', fontsize=12, framealpha=0.9)
        ax.grid(axis='y', alpha=0.3, linestyle='--')
        ax.set_axisbelow(True)
        
        plt.tight_layout()
        
        output_file = output_dir / f"in_degree_comparison_top{top_n}.png"
        plt.savefig(output_file, dpi=300, bbox_inches='tight')
        print(f"Saved in-degree comparison to {output_file}")
        
        svg_file = output_dir / f"in_degree_comparison_top{top_n}.svg"
        plt.savefig(svg_file, format='svg', bbox_inches='tight')
        
        plt.close()
        
        df = pd.DataFrame(all_data)
        csv_file = output_dir / f"in_degree_comparison_top{top_n}.csv"
        df.to_csv(csv_file, index=False)
        print(f"Saved in-degree comparison data to {csv_file}")
        
        return output_file
        
    except Exception as e:
        print(f"Error creating in-degree comparison: {e}")
        import traceback
        traceback.print_exc()
        return None


def create_out_degree_comparison(graphs_data: Dict[str, List[Dict]], output_dir: Path, top_n: int = 5):
    """
    Create a combined bar graph comparing top out-degree molecules across multiple extracted graphs.
    
    Args:
        graphs_data (Dict[str, List[Dict]]): Dictionary mapping graph names to their molecule data
        output_dir (Path): Directory to save the output
        top_n (int): Number of top molecules to display per graph (default: 5)
    """
    print(f"\nCreating combined out-degree comparison graph...")
    
    try:
        if not graphs_data or len(graphs_data) == 0:
            print("No graph data provided for comparison.")
            return None
        
        graph_names = list(graphs_data.keys())
        num_graphs = len(graph_names)
        
        # Match the out-degree comparison figure size
        fig, ax = plt.subplots(figsize=(14, 10))
        
        x_positions = range(top_n)
        bar_width = 0.8 / num_graphs
        
        # More opaque pastel colors that complement red/black molecular images
        pastel_colors = ['#B3D9E8', '#D4E8B3', '#FFE4B3', '#FFB3D9', '#E8B3FF', '#B3FFE4']
        edge_colors = ['#4A90A4', '#6B9B4D', '#CC8844', '#CC6688', '#9966CC', '#44CCAA']
        
        all_data = []
        for i, (graph_name, molecule_data) in enumerate(graphs_data.items()):
            top_molecules = molecule_data[:top_n]
            out_degrees = [d['out_degree'] for d in top_molecules]
            
            positions = [x + (i - num_graphs/2 + 0.5) * bar_width for x in x_positions]
            
            # Get simplified legend label based on what's being compared
            legend_label = _get_simplified_legend_label(graph_name, list(graphs_data.keys()))
            
            bars = ax.bar(positions, out_degrees, bar_width, 
                         label=legend_label, 
                         color=pastel_colors[i % len(pastel_colors)], 
                         alpha=1.0, 
                         edgecolor=edge_colors[i % len(edge_colors)], 
                         linewidth=2.5)
            
            # Store data for CSV and molecule matrix
            for j, mol_data in enumerate(top_molecules):
                all_data.append({
                    'graph': graph_name,
                    'rank': j + 1,
                    'formula': mol_data['formula'],
                    'smile': mol_data['smile'],
                    'in_degree': mol_data['in_degree'],
                    'out_degree': mol_data['out_degree'],
                    'total_degree': mol_data['total_degree'],
                    'iteration': mol_data['iteration']
                })
        
        # Standardized font sizes
        ax.set_xlabel('Rank', fontsize=27, fontweight='bold')
        ax.set_ylabel('Number of Products', fontsize=27, fontweight='bold')
        # ax.set_title(f'Top {top_n} Molecules by Out-Degree - Comparison\nOutgoing Reaction Products Across Networks', 
        #              fontsize=20, fontweight='bold', pad=20)
        
        # Set x-axis labels with rank numbers (just 1, 2, 3, 4, 5)
        ax.set_xticks(x_positions)
        ax.set_xticklabels([f'{i+1}' for i in x_positions], fontsize=25, fontweight='bold')
        
        # Increase y-axis tick label font size and make bold
        ax.tick_params(axis='y', labelsize=25)
        for label in ax.get_yticklabels():
            label.set_fontweight('bold')
        
        # Set Y-axis to show only integers
        ax.yaxis.set_major_locator(plt.MaxNLocator(integer=True))
        
        ax.legend(loc='upper right', fontsize=30, framealpha=0.9)
        ax.grid(axis='y', alpha=0.3, linestyle='--')
        ax.set_axisbelow(True)
        
        plt.tight_layout()
        
        output_file = output_dir / f"out_degree_comparison_top{top_n}.png"
        plt.savefig(output_file, dpi=300, bbox_inches='tight')
        print(f"Saved out-degree comparison to {output_file}")
        
        svg_file = output_dir / f"out_degree_comparison_top{top_n}.svg"
        plt.savefig(svg_file, format='svg', bbox_inches='tight')
        
        plt.close()
        
        df = pd.DataFrame(all_data)
        csv_file = output_dir / f"out_degree_comparison_top{top_n}.csv"
        df.to_csv(csv_file, index=False)
        print(f"Saved out-degree comparison data to {csv_file}")
        
        # Create high-quality individual molecule images with visible hydrogens
        molecules_for_images = []
        for graph_name, molecule_data in graphs_data.items():
            mol_dict = {}
            for mol_data in molecule_data[:top_n]:
                formula = mol_data.get('formula', 'Unknown')
                mol_dict[formula] = {
                    'smile': mol_data['smile'],
                    'iteration': mol_data.get('iteration', 0),
                    'out_degree': mol_data['out_degree']
                }
            molecules_for_images.append({'name': graph_name, 'data': mol_dict})
        
        comparison_name = "_".join([name.replace(" ", "_") for name in graph_names])
        create_high_quality_molecule_images(molecules_for_images, output_dir, 'Out-Degree', comparison_name)
        
        return output_file
        
    except Exception as e:
        print(f"Error creating out-degree comparison: {e}")
        import traceback
        traceback.print_exc()
        return None


def create_degree_centrality_molecule_grid(G: nx.DiGraph, output_dir: Path, graph_name: str, top_n: int = 9):
    """
    Create a grid image showing all top degree centrality molecules with their structures.
    Similar to the centrality visualization, but for degree centrality analysis.
    
    Args:
        G (nx.DiGraph): The NetworkX directed graph
        output_dir (Path): Directory to save the output
        graph_name (str): Name of the graph (for labeling)
        top_n (int): Number of top molecules to display (default: 9 for 3x3 grid)
        
    Returns:
        Path: Path to the saved image file
    """
    print(f"\nCreating degree centrality molecule grid for {graph_name} (top {top_n})...")
    
    try:
        # Get degree centrality values from graph nodes
        centrality = nx.get_node_attributes(G, 'degree_centrality')
        
        if not centrality:
            print("No degree_centrality data found in graph.")
            return None
        
        # Get total number of nodes for connection calculation
        total_nodes = len(G.nodes())
        
        # Get top N molecules by degree centrality
        top_molecules = sorted(centrality.items(), key=lambda x: x[1], reverse=True)[:top_n]
        
        # Create RDKit molecule objects for visualization
        mols = []
        legends = []
        
        print(f"\nTop {len(top_molecules)} molecules by degree centrality:")
        for rank, (smile, centrality_value) in enumerate(top_molecules):
            try:
                # Convert SMILES to RDKit molecule
                mol = Chem.MolFromSmiles(smile)
                if mol is None:
                    print(f"Could not parse SMILES: {smile[:50]}...")
                    continue
                
                # Get node attributes
                mol_formula = G.nodes[smile].get('molFormula', 'Unknown')
                iteration = G.nodes[smile].get('iteration', 'Unknown')
                
                # Calculate actual connections
                actual_connections = centrality_value * (total_nodes - 1)
                
                # Get in/out degrees
                in_degree = G.in_degree(smile)
                out_degree = G.out_degree(smile)
                
                # Add to molecules list
                mols.append(mol)
                
                # Create legend with all information
                legend = (f"#{rank+1}: {mol_formula}\n"
                         f"Connections: {actual_connections:.1f}\n"
                         f"In: {in_degree}, Out: {out_degree}\n"
                         f"Centrality: {centrality_value:.4f}")
                legends.append(legend)
                
                print(f"  Rank {rank+1}: {mol_formula} - {actual_connections:.1f} connections (centrality={centrality_value:.4f})")
                
            except Exception as e:
                print(f"Error processing molecule {smile[:50]}...: {e}")
                continue
        
        if not mols:
            print("No valid molecules found for visualization")
            return None
        
        # Create grid image
        img = Draw.MolsToGridImage(
            mols,
            molsPerRow=3,
            subImgSize=(350, 350),
            legends=legends,
            useSVG=False,
            returnPNG=False
        )
        
        # Save the image
        output_file = output_dir / f"degree_centrality_molecules_{graph_name}.png"
        img.save(str(output_file))
        print(f"Saved degree centrality molecule grid to {output_file}")
        
        return output_file
        
    except Exception as e:
        print(f"Error creating degree centrality molecule grid: {e}")
        import traceback
        traceback.print_exc()
        return None


def create_in_degree_molecule_grid(G: nx.DiGraph, output_dir: Path, graph_name: str, top_n: int = 9):
    """
    Create a grid image showing all top in-degree molecules with their structures.
    
    Args:
        G (nx.DiGraph): The NetworkX directed graph
        output_dir (Path): Directory to save the output
        graph_name (str): Name of the graph (for labeling)
        top_n (int): Number of top molecules to display (default: 9 for 3x3 grid)
        
    Returns:
        Path: Path to the saved image file
    """
    print(f"\nCreating in-degree molecule grid for {graph_name} (top {top_n})...")
    
    try:
        # Get in-degree for all nodes
        in_degrees = dict(G.in_degree())
        
        if not in_degrees:
            print("No in-degree data found in graph.")
            return None
        
        # Get top N molecules by in-degree
        top_molecules = sorted(in_degrees.items(), key=lambda x: x[1], reverse=True)[:top_n]
        
        # Create RDKit molecule objects for visualization
        mols = []
        legends = []
        
        print(f"\nTop {len(top_molecules)} molecules by in-degree:")
        for rank, (smile, in_deg) in enumerate(top_molecules):
            try:
                # Convert SMILES to RDKit molecule
                mol = Chem.MolFromSmiles(smile)
                if mol is None:
                    print(f"Could not parse SMILES: {smile[:50]}...")
                    continue
                
                # Get node attributes
                mol_formula = G.nodes[smile].get('molFormula', 'Unknown')
                iteration = G.nodes[smile].get('iteration', 'Unknown')
                out_deg = G.out_degree(smile)
                total_deg = in_deg + out_deg
                
                # Add to molecules list
                mols.append(mol)
                
                # Create legend
                legend = (f"#{rank+1}: {mol_formula}\n"
                         f"In-Degree: {in_deg}\n"
                         f"Out-Degree: {out_deg}\n"
                         f"Total: {total_deg}")
                legends.append(legend)
                
                print(f"  Rank {rank+1}: {mol_formula} - In: {in_deg}, Out: {out_deg}")
                
            except Exception as e:
                print(f"Error processing molecule {smile[:50]}...: {e}")
                continue
        
        if not mols:
            print("No valid molecules found for visualization")
            return None
        
        # Create grid image
        img = Draw.MolsToGridImage(
            mols,
            molsPerRow=3,
            subImgSize=(350, 350),
            legends=legends,
            useSVG=False,
            returnPNG=False
        )
        
        # Save the image
        output_file = output_dir / f"in_degree_molecules_{graph_name}.png"
        img.save(str(output_file))
        print(f"Saved in-degree molecule grid to {output_file}")
        
        return output_file
        
    except Exception as e:
        print(f"Error creating in-degree molecule grid: {e}")
        import traceback
        traceback.print_exc()
        return None


def create_out_degree_molecule_grid(G: nx.DiGraph, output_dir: Path, graph_name: str, top_n: int = 9):
    """
    Create a grid image showing all top out-degree molecules with their structures.
    
    Args:
        G (nx.DiGraph): The NetworkX directed graph
        output_dir (Path): Directory to save the output
        graph_name (str): Name of the graph (for labeling)
        top_n (int): Number of top molecules to display (default: 9 for 3x3 grid)
        
    Returns:
        Path: Path to the saved image file
    """
    print(f"\nCreating out-degree molecule grid for {graph_name} (top {top_n})...")
    
    try:
        # Get out-degree for all nodes
        out_degrees = dict(G.out_degree())
        
        if not out_degrees:
            print("No out-degree data found in graph.")
            return None
        
        # Get top N molecules by out-degree
        top_molecules = sorted(out_degrees.items(), key=lambda x: x[1], reverse=True)[:top_n]
        
        # Create RDKit molecule objects for visualization
        mols = []
        legends = []
        
        print(f"\nTop {len(top_molecules)} molecules by out-degree:")
        for rank, (smile, out_deg) in enumerate(top_molecules):
            try:
                # Convert SMILES to RDKit molecule
                mol = Chem.MolFromSmiles(smile)
                if mol is None:
                    print(f"Could not parse SMILES: {smile[:50]}...")
                    continue
                
                # Get node attributes
                mol_formula = G.nodes[smile].get('molFormula', 'Unknown')
                iteration = G.nodes[smile].get('iteration', 'Unknown')
                in_deg = G.in_degree(smile)
                total_deg = in_deg + out_deg
                
                # Add to molecules list
                mols.append(mol)
                
                # Create legend
                legend = (f"#{rank+1}: {mol_formula}\n"
                         f"Out-Degree: {out_deg}\n"
                         f"In-Degree: {in_deg}\n"
                         f"Total: {total_deg}")
                legends.append(legend)
                
                print(f"  Rank {rank+1}: {mol_formula} - Out: {out_deg}, In: {in_deg}")
                
            except Exception as e:
                print(f"Error processing molecule {smile[:50]}...: {e}")
                continue
        
        if not mols:
            print("No valid molecules found for visualization")
            return None
        
        # Create grid image
        img = Draw.MolsToGridImage(
            mols,
            molsPerRow=3,
            subImgSize=(350, 350),
            legends=legends,
            useSVG=False,
            returnPNG=False
        )
        
        # Save the image
        output_file = output_dir / f"out_degree_molecules_{graph_name}.png"
        img.save(str(output_file))
        print(f"Saved out-degree molecule grid to {output_file}")
        
        return output_file
        
    except Exception as e:
        print(f"Error creating out-degree molecule grid: {e}")
        import traceback
        traceback.print_exc()
        return None


def create_betweenness_centrality_bar_graph(G: nx.Graph, output_dir: Path, graph_name: str, top_n: int = 5):
    """
    Create a bar graph showing the top molecules by betweenness centrality.
    
    Args:
        G (nx.Graph): The NetworkX graph
        output_dir (Path): Directory to save the output
        graph_name (str): Name of the graph (for labeling)
        top_n (int): Number of top molecules to display (default: 5)
        
    Returns:
        dict: Dictionary with molecule data for comparison graphs
    """
    print(f"\nCreating betweenness centrality bar graph for {graph_name} (top {top_n})...")
    
    # Create subdirectory for betweenness centrality outputs
    betweenness_dir = output_dir / "betweenness_centrality"
    betweenness_dir.mkdir(exist_ok=True)
    
    try:
        # Calculate betweenness centrality (unnormalized to get actual pathway counts)
        print("  Calculating betweenness centrality...")
        centrality_normalized = nx.betweenness_centrality(G, normalized=True)
        centrality_unnormalized = nx.betweenness_centrality(G, normalized=False)
        
        if not centrality_normalized:
            print("No betweenness centrality data could be calculated.")
            return None
        
        # Get top N molecules by betweenness centrality (using normalized for ranking)
        top_molecules = sorted(centrality_normalized.items(), key=lambda x: x[1], reverse=True)[:top_n]
        
        # Prepare data for plotting
        molecule_data = []
        for rank, (smile, centrality_value) in enumerate(top_molecules):
            try:
                # Get node attributes
                mol_formula = G.nodes[smile].get('molFormula', 'Unknown')
                iteration = G.nodes[smile].get('iteration', 'Unknown')
                
                # Get unnormalized value (actual pathway count)
                pathway_count = centrality_unnormalized[smile]
                
                molecule_data.append({
                    'rank': rank + 1,
                    'smile': smile,
                    'formula': mol_formula,
                    'centrality': centrality_value,
                    'pathway_count': pathway_count,
                    'iteration': iteration
                })
                
                print(f"  Rank {rank+1}: {mol_formula} - Pathways: {pathway_count:.1f} (Centrality: {centrality_value:.4f})")
                
            except Exception as e:
                print(f"Error processing molecule {smile[:50]}...: {e}")
                continue
        
        if not molecule_data:
            print("No valid molecules found for visualization")
            return None
        
        # Create the bar graph (standardized size)
        fig, ax = plt.subplots(figsize=(14, 10))
        
        # Extract data for plotting (use pathway counts instead of normalized centrality)
        ranks = [d['rank'] for d in molecule_data]
        pathway_counts = [d['pathway_count'] for d in molecule_data]
        
        # Create bars with more opaque violet/purple pastel color
        bars = ax.bar(ranks, pathway_counts, color='#E8B3FF', alpha=1.0, 
                     edgecolor='#9966CC', linewidth=2.5)
        
        # Overlay transparent molecular images on each bar
        print("  Adding molecular structure overlays...")
        for i, mol_data in enumerate(molecule_data):
            smile = mol_data['smile']
            
            # Create transparent molecular image
            img = create_transparent_mol_image(smile)
            
            if img is not None:
                # Create OffsetImage for matplotlib
                imagebox = OffsetImage(img, zoom=0.25, alpha=1.0)
                
                # Position the image in the center of the bar
                bar = bars[i]
                x_pos = bar.get_x() + bar.get_width() / 2.0
                y_pos = bar.get_height() / 2.0
                
                # Add the image to the plot
                ab = AnnotationBbox(imagebox, (x_pos, y_pos), frameon=False)
                ax.add_artist(ab)
        
        # Add value labels on top of each bar (showing pathway counts)
        for bar, pathway_count in zip(bars, pathway_counts):
            height = bar.get_height()
            ax.text(bar.get_x() + bar.get_width()/2., height,
                   f'{pathway_count:.0f}',
                   ha='center', va='bottom', fontsize=16, fontweight='bold')
        
        # Customize the plot (standardized fonts)
        ax.set_xlabel('Molecule Rank', fontsize=18, fontweight='bold')
        ax.set_ylabel('Number of Shortest Paths', fontsize=18, fontweight='bold')
        # ax.set_title(f'Top {top_n} Molecules by Betweenness (Pathway Count) - {graph_name}', 
        #             fontsize=20, fontweight='bold', pad=20)
        
        # Set x-axis ticks and labels with molecular formulas
        formulas = [d['formula'] for d in molecule_data]
        ax.set_xticks(ranks)
        ax.set_xticklabels(formulas, fontsize=12, rotation=45, ha='right',
                          bbox=dict(boxstyle='round,pad=0.3', facecolor='white', 
                                   alpha=0.7, edgecolor='none'))
        
        ax.tick_params(axis='y', labelsize=16)
        ax.grid(axis='y', alpha=0.3, linestyle='--')
        
        # Adjust layout to prevent label cutoff
        plt.tight_layout()
        
        # Save the figure in multiple formats
        output_file_png = betweenness_dir / f"betweenness_centrality_{graph_name}.png"
        output_file_svg = betweenness_dir / f"betweenness_centrality_{graph_name}.svg"
        
        fig.savefig(str(output_file_png), dpi=300, bbox_inches='tight')
        fig.savefig(str(output_file_svg), bbox_inches='tight')
        plt.close()
        
        print(f"Saved betweenness centrality bar graph to {output_file_png}")
        print(f"Saved betweenness centrality bar graph to {output_file_svg}")
        
        # Also create grid visualization
        create_betweenness_centrality_molecule_grid(G, betweenness_dir, graph_name, top_n=9)
        
        # Save the data to CSV
        df = pd.DataFrame(molecule_data)
        csv_file = betweenness_dir / f"betweenness_centrality_{graph_name}.csv"
        df.to_csv(csv_file, index=False)
        print(f"Saved betweenness centrality data to {csv_file}")
        
        return molecule_data
        
    except Exception as e:
        print(f"Error creating betweenness centrality bar graph: {e}")
        import traceback
        traceback.print_exc()
        return None


def create_combined_betweenness_centrality_comparison(graphs_data: Dict[str, List[Dict[str, Any]]], 
                                                      output_dir: Path, 
                                                      top_n: int = 5):
    """
    Create a comparison bar graph showing betweenness centrality across multiple graphs.
    
    Args:
        graphs_data (dict): Dictionary mapping graph names to their molecule data lists
        output_dir (Path): Directory to save the output
        top_n (int): Number of top molecules to compare (default: 5)
        
    Returns:
        Path: Path to the saved comparison graph
    """
    print(f"\nCreating combined betweenness centrality comparison (top {top_n})...")
    
    try:
        # Standardized figure size
        fig, ax = plt.subplots(figsize=(14, 10))
        
        # Prepare data for grouped bars
        num_graphs = len(graphs_data)
        bar_width = 0.8 / num_graphs
        x_positions = np.arange(top_n)
        
        # More opaque pastel colors for different graphs
        pastel_colors = ['#B3D9E8', '#D4E8B3', '#FFE4B3', '#FFB3D9', '#E8B3FF', '#B3FFE4']
        edge_colors = ['#4A90A4', '#6B9B4D', '#CC8844', '#CC6688', '#9966CC', '#44CCAA']
        
        # Plot bars for each graph
        for i, (graph_name, molecule_data) in enumerate(graphs_data.items()):
            # Get top N molecules
            top_molecules = molecule_data[:top_n]
            
            # Extract pathway counts (unnormalized betweenness)
            pathway_counts = [m['pathway_count'] for m in top_molecules]
            
            # Calculate positions for this graph's bars
            positions = x_positions + i * bar_width
            
            # Get simplified legend label based on what's being compared
            legend_label = _get_simplified_legend_label(graph_name, list(graphs_data.keys()))
            
            # Create bars with pastel colors (fully opaque)
            bars = ax.bar(positions, pathway_counts, bar_width, 
                         label=legend_label,
                         color=pastel_colors[i % len(pastel_colors)],
                         alpha=1.0,
                         edgecolor=edge_colors[i % len(edge_colors)],
                         linewidth=2.5)
        
        # Standardized font sizes
        ax.set_xlabel('Rank', fontsize=27, fontweight='bold')
        ax.set_ylabel('Number of Shortest Paths', fontsize=27, fontweight='bold')
        # ax.set_title(f'Betweenness Centrality Comparison - Cl initiated Networks', 
        #             fontsize=20, fontweight='bold', pad=20)
        
        # Set x-axis labels to show just rank numbers (just 1, 2, 3, 4, 5)
        ax.set_xticks(x_positions + bar_width * (num_graphs - 1) / 2)
        ax.set_xticklabels([f'{i+1}' for i in x_positions], fontsize=25, fontweight='bold')
        
        # Increase y-axis tick label font size and make bold
        ax.tick_params(axis='y', labelsize=25)
        for label in ax.get_yticklabels():
            label.set_fontweight('bold')
        
        # Set Y-axis to show only integers
        ax.yaxis.set_major_locator(plt.MaxNLocator(integer=True))
        
        ax.legend(fontsize=30, loc='upper right')
        ax.grid(axis='y', alpha=0.3, linestyle='--')
        
        # Adjust layout
        plt.tight_layout()
        
        # Save the figure
        output_file = output_dir / f"betweenness_centrality_comparison_top{top_n}.png"
        output_file_svg = output_dir / f"betweenness_centrality_comparison_top{top_n}.svg"
        
        fig.savefig(str(output_file), dpi=300, bbox_inches='tight')
        fig.savefig(str(output_file_svg), bbox_inches='tight')
        plt.close()
        
        print(f"Saved betweenness centrality comparison to {output_file}")
        
        # Save comparison data to CSV
        all_data = []
        for graph_name, molecule_data in graphs_data.items():
            for mol in molecule_data[:top_n]:
                all_data.append({
                    'graph': graph_name,
                    'rank': mol['rank'],
                    'formula': mol['formula'],
                    'centrality': mol['centrality'],
                    'pathway_count': mol['pathway_count'],
                    'smile': mol['smile']
                })
        
        df = pd.DataFrame(all_data)
        csv_file = output_dir / f"betweenness_centrality_comparison_top{top_n}.csv"
        df.to_csv(csv_file, index=False)
        print(f"Saved betweenness centrality comparison data to {csv_file}")
        
        # Create high-quality individual molecule images with visible hydrogens
        molecules_for_images = []
        for graph_name, molecule_data in graphs_data.items():
            mol_dict = {}
            for mol_data in molecule_data[:top_n]:
                formula = mol_data.get('formula', 'Unknown')
                mol_dict[formula] = {
                    'smile': mol_data['smile'],
                    'iteration': mol_data.get('iteration', 0),
                    'pathway_count': mol_data['pathway_count']
                }
            molecules_for_images.append({'name': graph_name, 'data': mol_dict})
        
        graph_names = list(graphs_data.keys())
        comparison_name = "_".join([name.replace(" ", "_") for name in graph_names])
        create_high_quality_molecule_images(molecules_for_images, output_dir, 'Betweenness', comparison_name)
        
        return output_file
        
    except Exception as e:
        print(f"Error creating betweenness centrality comparison: {e}")
        import traceback
        traceback.print_exc()
        return None


def create_betweenness_centrality_molecule_grid(G: nx.Graph, output_dir: Path, graph_name: str, top_n: int = 9):
    """
    Create a grid image showing all top betweenness centrality molecules with their structures.
    
    Args:
        G (nx.Graph): The NetworkX graph
        output_dir (Path): Directory to save the output
        graph_name (str): Name of the graph (for labeling)
        top_n (int): Number of top molecules to display (default: 9 for 3x3 grid)
        
    Returns:
        Path: Path to the saved image file
    """
    print(f"\nCreating betweenness centrality molecule grid for {graph_name} (top {top_n})...")
    
    try:
        # Calculate betweenness centrality (both normalized and unnormalized)
        centrality_normalized = nx.betweenness_centrality(G, normalized=True)
        centrality_unnormalized = nx.betweenness_centrality(G, normalized=False)
        
        if not centrality_normalized:
            print("No betweenness centrality data could be calculated.")
            return None
        
        # Get top N molecules by betweenness centrality
        top_molecules = sorted(centrality_normalized.items(), key=lambda x: x[1], reverse=True)[:top_n]
        
        # Create RDKit molecule objects for visualization
        mols = []
        legends = []
        
        print(f"\nTop {len(top_molecules)} molecules by betweenness centrality:")
        for rank, (smile, centrality_value) in enumerate(top_molecules):
            try:
                # Convert SMILES to RDKit molecule
                mol = Chem.MolFromSmiles(smile)
                if mol is None:
                    print(f"Could not parse SMILES: {smile[:50]}...")
                    continue
                
                # Get node attributes
                mol_formula = G.nodes[smile].get('molFormula', 'Unknown')
                iteration = G.nodes[smile].get('iteration', 'Unknown')
                
                # Get degree for context
                degree = G.degree(smile)
                
                # Get pathway count (unnormalized)
                pathway_count = centrality_unnormalized[smile]
                
                # Add to molecules list
                mols.append(mol)
                
                # Create legend with all information
                legend = (f"#{rank+1}: {mol_formula}\n"
                         f"Pathways: {pathway_count:.0f}\n"
                         f"Degree: {degree}\n"
                         f"Iteration: {iteration}")
                legends.append(legend)
                
                print(f"  Rank {rank+1}: {mol_formula} - Pathways: {pathway_count:.0f}, Degree: {degree}")
                
            except Exception as e:
                print(f"Error processing molecule {smile[:50]}...: {e}")
                continue
        
        if not mols:
            print("No valid molecules found for visualization")
            return None
        
        # Create grid image
        img = Draw.MolsToGridImage(
            mols,
            molsPerRow=3,
            subImgSize=(350, 350),
            legends=legends,
            useSVG=False,
            returnPNG=False
        )
        
        # Save the image
        output_file = output_dir / f"betweenness_centrality_molecules_{graph_name}.png"
        img.save(str(output_file))
        print(f"Saved betweenness centrality molecule grid to {output_file}")
        
        return output_file
        
    except Exception as e:
        print(f"Error creating betweenness centrality molecule grid: {e}")
        import traceback
        traceback.print_exc()
        return None


def create_persistence_analysis(graphs_data: Dict[str, List[Dict]], output_dir: Path, 
                                metric_name: str, top_n: int = 10):
    """
    Create a persistence analysis visualization showing which molecules appear across multiple networks.
    Similar to analyze_persistent_centrality in GraphAnalysis.py but integrated with visualization.
    
    Args:
        graphs_data (Dict[str, List[Dict]]): Dictionary mapping graph names to their molecule data
        output_dir (Path): Directory to save the output
        metric_name (str): Name of the metric being analyzed (e.g., 'degree_centrality', 'in_degree')
        top_n (int): Number of top molecules to analyze (default: 10)
        
    Returns:
        Path: Path to the saved persistence analysis files
    """
    print(f"\nCreating persistence analysis for {metric_name} (top {top_n})...")
    
    try:
        if not graphs_data or len(graphs_data) < 2:
            print("Need at least 2 graphs for persistence analysis.")
            return None
        
        # Track molecule appearances across networks
        # Structure: {smile: {'formula': str, 'ranks': {graph_name: rank}, 'values': {graph_name: value}}}
        molecule_appearances = {}
        
        for graph_name, molecule_data in graphs_data.items():
            for rank_idx, mol_data in enumerate(molecule_data[:top_n]):
                smile = mol_data['smile']
                rank = rank_idx + 1  # Rank is 1-based
                
                if smile not in molecule_appearances:
                    molecule_appearances[smile] = {
                        'formula': mol_data.get('formula', 'Unknown'),
                        'ranks': {},
                        'values': {},
                        'appearances': 0,
                        'graphs': []
                    }
                
                molecule_appearances[smile]['ranks'][graph_name] = rank
                molecule_appearances[smile]['appearances'] += 1
                molecule_appearances[smile]['graphs'].append(graph_name)
                
                # Store the actual metric value (varies by metric type)
                if 'centrality' in mol_data:
                    molecule_appearances[smile]['values'][graph_name] = mol_data['centrality']
                elif 'pathway_count' in mol_data:
                    molecule_appearances[smile]['values'][graph_name] = mol_data['pathway_count']
                elif 'actual_connections' in mol_data:
                    molecule_appearances[smile]['values'][graph_name] = mol_data['actual_connections']
                elif 'in_degree' in mol_data:
                    molecule_appearances[smile]['values'][graph_name] = mol_data['in_degree']
                elif 'out_degree' in mol_data:
                    molecule_appearances[smile]['values'][graph_name] = mol_data['out_degree']
                elif 'out_degree' in mol_data:
                    molecule_appearances[smile]['values'][graph_name] = mol_data['out_degree']
        
        # Calculate persistence metrics (similar to GraphAnalysis.py)
        total_graphs = len(graphs_data)
        persistence_data = []
        
        for smile, data in molecule_appearances.items():
            num_appearances = data['appearances']
            ranks = list(data['ranks'].values())
            avg_rank = sum(ranks) / len(ranks)
            
            # Calculate rank variance and stability
            rank_variance = sum((r - avg_rank) ** 2 for r in ranks) / len(ranks) if len(ranks) > 1 else 0
            rank_stability = 1.0 / (1.0 + rank_variance)  # Higher = more stable
            
            # Calculate frequency and persistence score (as in GraphAnalysis.py)
            frequency = num_appearances / total_graphs
            persistence_score = frequency * (1 + 1/avg_rank)  # Prioritizes frequent + high rank
            
            persistence_data.append({
                'smile': smile,
                'formula': data['formula'],
                'appearances': num_appearances,
                'frequency': frequency,
                'avg_rank': avg_rank,
                'rank_variance': rank_variance,
                'rank_stability': rank_stability,
                'persistence_score': persistence_score,
                'networks': ', '.join(data['graphs']),
                'ranks_by_network': data['ranks'],
                'values_by_network': data['values']
            })
        
        # Sort by persistence score (descending), then by average rank (ascending)
        persistence_data.sort(key=lambda x: (-x['persistence_score'], x['avg_rank']))
        
        # Print statistics
        print(f"\nPersistence Statistics for {metric_name}:")
        print(f"  Total unique molecules in top {top_n}: {len(persistence_data)}")
        print(f"  Molecules in all networks: {sum(1 for d in persistence_data if d['appearances'] == total_graphs)}")
        print(f"  Molecules in multiple networks: {sum(1 for d in persistence_data if d['appearances'] > 1)}")
        print(f"  Network-specific molecules: {sum(1 for d in persistence_data if d['appearances'] == 1)}")
        
        print(f"\nTop 10 persistent molecules by {metric_name}:")
        for i, mol in enumerate(persistence_data[:10]):
            freq_percent = mol['frequency'] * 100
            print(f"  #{i+1}: {mol['formula']} - Score: {mol['persistence_score']:.2f} "
                  f"(Freq: {freq_percent:.0f}%, Avg Rank: {mol['avg_rank']:.1f})")
        
        # Create visualization
        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(18, 8))
        
        # Plot 1: Molecule persistence (how many networks they appear in)
        persistent_mols = persistence_data[:15]  # Top 15 most persistent
        formulas = [d['formula'] for d in persistent_mols]
        appearances = [d['appearances'] for d in persistent_mols]
        
        bars1 = ax1.barh(range(len(formulas)), appearances, color='#CC99DD', alpha=1.0, 
                        edgecolor='#9966CC', linewidth=2)
        
        ax1.set_yticks(range(len(formulas)))
        ax1.set_yticklabels(formulas, fontsize=11, fontweight='bold')
        ax1.set_xlabel('Number of Networks', fontsize=14, fontweight='bold')
        ax1.set_title(f'Molecule Persistence Across Networks\n({metric_name.replace("_", " ").title()})', 
                     fontsize=16, fontweight='bold')
        ax1.tick_params(axis='x', labelsize=12)
        for label in ax1.get_xticklabels():
            label.set_fontweight('bold')
        ax1.grid(axis='x', alpha=0.3, linestyle='--')
        ax1.set_axisbelow(True)
        
        # Add value labels
        for i, (bar, count) in enumerate(zip(bars1, appearances)):
            ax1.text(count + 0.1, bar.get_y() + bar.get_height()/2, 
                    f'{count}/{len(graphs_data)}',
                    ha='left', va='center', fontsize=10, fontweight='bold')
        
        # Plot 2: Rank stability heatmap
        # Select molecules that appear in multiple networks
        multi_network_mols = [d for d in persistence_data if d['appearances'] > 1][:10]
        
        if multi_network_mols:
            graph_names = list(graphs_data.keys())
            # Simplify graph names using intelligent detection
            simplified_names = []
            for name in graph_names:
                simplified_names.append(_get_simplified_legend_label(name, graph_names))
            
            # Create rank matrix
            rank_matrix = []
            mol_labels = []
            for mol_data in multi_network_mols:
                ranks_row = []
                for graph_name in graph_names:
                    rank = mol_data['ranks_by_network'].get(graph_name, None)
                    ranks_row.append(rank if rank is not None else top_n + 1)  # Use top_n+1 for missing
                rank_matrix.append(ranks_row)
                mol_labels.append(mol_data['formula'])
            
            # Create heatmap
            rank_matrix = np.array(rank_matrix)
            im = ax2.imshow(rank_matrix, cmap='RdYlGn_r', aspect='auto', vmin=1, vmax=top_n+1)
            
            # Set ticks and labels
            ax2.set_xticks(range(len(simplified_names)))
            ax2.set_xticklabels(simplified_names, fontsize=12, fontweight='bold', rotation=45, ha='right')
            ax2.set_yticks(range(len(mol_labels)))
            ax2.set_yticklabels(mol_labels, fontsize=11, fontweight='bold')
            
            ax2.set_title('Rank Consistency Across Networks\n(Lower rank = better)', 
                         fontsize=16, fontweight='bold')
            
            # Add colorbar
            cbar = plt.colorbar(im, ax=ax2)
            cbar.set_label('Rank Position', fontsize=12, fontweight='bold')
            cbar.ax.tick_params(labelsize=11)
            for label in cbar.ax.get_yticklabels():
                label.set_fontweight('bold')
            
            # Add rank values as text
            for i in range(len(mol_labels)):
                for j in range(len(simplified_names)):
                    rank = rank_matrix[i, j]
                    if rank <= top_n:
                        text = ax2.text(j, i, f'{int(rank)}',
                                      ha='center', va='center', 
                                      color='white' if rank <= top_n/2 else 'black',
                                      fontsize=10, fontweight='bold')
        else:
            ax2.text(0.5, 0.5, 'No molecules appear in multiple networks', 
                    ha='center', va='center', fontsize=14,
                    transform=ax2.transAxes)
            ax2.set_xticks([])
            ax2.set_yticks([])
        
        plt.tight_layout()
        
        # Save the figure
        output_file = output_dir / f"{metric_name}_persistence_analysis.png"
        output_file_svg = output_dir / f"{metric_name}_persistence_analysis.svg"
        
        fig.savefig(str(output_file), dpi=300, bbox_inches='tight')
        fig.savefig(str(output_file_svg), bbox_inches='tight')
        plt.close()
        
        print(f"Saved persistence analysis to {output_file}")
        
        # Save persistence data to CSV (following GraphAnalysis.py structure)
        csv_data = []
        for rank_idx, mol in enumerate(persistence_data):
            row = {
                'Rank': rank_idx + 1,
                'SMILES': mol['smile'],
                'Molecular Formula': mol['formula'],
                'Persistence Score': f"{mol['persistence_score']:.4f}",
                'Frequency': f"{mol['frequency']:.2f}",
                'Avg Rank': f"{mol['avg_rank']:.2f}",
                'Rank Variance': f"{mol['rank_variance']:.3f}",
                'Rank Stability': f"{mol['rank_stability']:.3f}",
                'Appearances': mol['appearances'],
                'Total Graphs': total_graphs,
                'Graphs': mol['networks']
            }
            # Add individual network ranks
            for graph_name in graphs_data.keys():
                rank = mol['ranks_by_network'].get(graph_name, 'N/A')
                row[f'Rank_in_{graph_name}'] = rank
            # Add individual network values
            for graph_name in graphs_data.keys():
                value = mol['values_by_network'].get(graph_name, 'N/A')
                if isinstance(value, (int, float)) and value != 'N/A':
                    row[f'Value_in_{graph_name}'] = f"{value:.4f}"
                else:
                    row[f'Value_in_{graph_name}'] = value
            csv_data.append(row)
        
        df = pd.DataFrame(csv_data)
        csv_file = output_dir / f"{metric_name}_persistence_data.csv"
        df.to_csv(csv_file, index=False)
        print(f"Saved persistence data to {csv_file}")
        
        return output_file
        
    except Exception as e:
        print(f"Error creating persistence analysis: {e}")
        import traceback
        traceback.print_exc()
        return None


def create_combined_centrality_molecule_grid(G: nx.DiGraph, output_dir: Path, graph_name: str, top_n: int = 5):
    """
    Create a combined grid image showing molecules from both betweenness centrality and out-degree,
    with alphabetic labels (A, B, C, etc.) for all unique molecules across both metrics.
    Uses Indigo for high-quality molecular structure rendering.
    
    Args:
        G (nx.DiGraph): The NetworkX directed graph
        output_dir (Path): Directory to save the output
        graph_name (str): Name of the graph (for labeling)
        top_n (int): Number of top molecules to display per metric (default: 5)
        
    Returns:
        Path: Path to the saved image file
    """
    print(f"\nCreating combined centrality molecule grid for {graph_name} (top {top_n} each)...")
    
    try:
        # Get betweenness centrality data
        print("  Calculating betweenness centrality...")
        centrality_normalized = nx.betweenness_centrality(G, normalized=True)
        centrality_unnormalized = nx.betweenness_centrality(G, normalized=False)
        
        if not centrality_normalized:
            print("No betweenness centrality data could be calculated.")
            return None
        
        # Get top N molecules by betweenness centrality
        top_betweenness = sorted(centrality_normalized.items(), key=lambda x: x[1], reverse=True)[:top_n]
        
        # Get out-degree data
        out_degrees = dict(G.out_degree())
        top_out_degree = sorted(out_degrees.items(), key=lambda x: x[1], reverse=True)[:top_n]
        
        # Collect all unique molecules and assign alphabetic labels
        molecule_dict = {}  # {smile: {'label': 'A', 'betweenness_rank': 1 or None, 'out_degree_rank': 2 or None}}
        current_label = ord('A')
        
        # First pass: collect all unique molecules from both metrics
        all_molecules = []
        
        # Add betweenness centrality molecules
        for rank, (smile, _) in enumerate(top_betweenness):
            if smile not in molecule_dict:
                molecule_dict[smile] = {
                    'label': chr(current_label),
                    'betweenness_rank': rank + 1,
                    'out_degree_rank': None,
                    'betweenness_value': centrality_unnormalized[smile],
                    'out_degree_value': None
                }
                all_molecules.append(smile)
                current_label += 1
            else:
                molecule_dict[smile]['betweenness_rank'] = rank + 1
                molecule_dict[smile]['betweenness_value'] = centrality_unnormalized[smile]
        
        # Add out-degree molecules
        for rank, (smile, out_deg) in enumerate(top_out_degree):
            if smile not in molecule_dict:
                molecule_dict[smile] = {
                    'label': chr(current_label),
                    'betweenness_rank': None,
                    'out_degree_rank': rank + 1,
                    'betweenness_value': None,
                    'out_degree_value': out_deg
                }
                all_molecules.append(smile)
                current_label += 1
            else:
                molecule_dict[smile]['out_degree_rank'] = rank + 1
                molecule_dict[smile]['out_degree_value'] = out_deg
        
        print(f"\nTotal unique molecules across both metrics: {len(all_molecules)}")
        print("\nMolecule labels and rankings:")
        
        # Generate molecule images and data
        mol_images = []
        mol_data = []
        
        for smile in all_molecules:
            try:
                # Get node attributes
                mol_formula = G.nodes[smile].get('molFormula', 'Unknown')
                iteration = G.nodes[smile].get('iteration', 'Unknown')
                
                # Get molecule info
                info = molecule_dict[smile]
                label = info['label']
                
                # Generate molecule image using standardized renderer
                with tempfile.NamedTemporaryFile(mode='w', suffix='.svg', delete=False) as tmp_file:
                    tmp_path = tmp_file.name
                
                result = generate_molecule_image(smile, tmp_path)
                
                if result is None:
                    print(f"    ✗ Failed to render molecule {label}")
                    continue
                
                transparent_path, white_path = result
                
                # Load the white background image (for the grid display)
                # Convert SVG to PNG for PIL compatibility
                try:
                    import cairosvg
                    png_bytes = cairosvg.svg2png(url=white_path, output_width=300, output_height=300)
                    img = Image.open(BytesIO(png_bytes))
                except ImportError:
                    # Fallback: use RDKit to generate PNG directly
                    mol = Chem.MolFromSmiles(smile)
                    AllChem.Compute2DCoords(mol)
                    from rdkit.Chem import Draw as RDKitDraw
                    drawer = RDKitDraw.rdMolDraw2D.MolDraw2DCairo(300, 300)
                    drawer.drawOptions().bondLineWidth = 2.5
                    drawer.drawOptions().minFontSize = 24
                    drawer.drawOptions().maxFontSize = 24
                    drawer.DrawMolecule(mol)
                    drawer.FinishDrawing()
                    png_bytes = drawer.GetDrawingText()
                    img = Image.open(BytesIO(png_bytes))
                
                # Clean up temporary files
                try:
                    os.unlink(tmp_path)
                    os.unlink(transparent_path)
                    os.unlink(white_path)
                except:
                    pass
                
                mol_images.append(img)
                
                # Create legend text
                legend_parts = [f"{label}. {mol_formula}"]
                
                if info['betweenness_rank'] is not None:
                    legend_parts.append(f"Betw: #{info['betweenness_rank']}")
                
                if info['out_degree_rank'] is not None:
                    legend_parts.append(f"Out-Deg: #{info['out_degree_rank']}")
                
                legend = '\n'.join(legend_parts)
                
                mol_data.append({
                    'label': label,
                    'formula': mol_formula,
                    'legend': legend,
                    'smile': smile
                })
                
                # Print summary
                betw_str = f"Betw #{info['betweenness_rank']}" if info['betweenness_rank'] else "---"
                out_deg_str = f"Out-Deg #{info['out_degree_rank']}" if info['out_degree_rank'] else "---"
                print(f"  {label}: {mol_formula} - {betw_str}, {out_deg_str}")
                
            except Exception as e:
                print(f"Error processing molecule {smile[:50]}...: {e}")
                continue
        
        if not mol_images:
            print("No valid molecules found for visualization")
            return None
        
        # Calculate grid layout (prefer wider layout for better viewing)
        n_mols = len(mol_images)
        mols_per_row = min(4, n_mols)  # 4 columns max
        n_rows = (n_mols + mols_per_row - 1) // mols_per_row
        
        # Create matplotlib figure with grid (increased height for labels)
        fig_width = mols_per_row * 4.0
        fig_height = n_rows * 5.5  # Increased height to accommodate labels
        fig, axes = plt.subplots(n_rows, mols_per_row, figsize=(fig_width, fig_height))
        
        # Ensure axes is 2D array
        if n_rows == 1 and mols_per_row == 1:
            axes = np.array([[axes]])
        elif n_rows == 1:
            axes = axes.reshape(1, -1)
        elif mols_per_row == 1:
            axes = axes.reshape(-1, 1)
        
        # Plot molecules in grid
        for idx, (img, data) in enumerate(zip(mol_images, mol_data)):
            row = idx // mols_per_row
            col = idx % mols_per_row
            ax = axes[row, col]
            
            # Display molecule image
            ax.imshow(img)
            ax.axis('off')
            
            # Add legend below image with more spacing
            ax.text(0.5, -0.08, data['legend'],  # Moved further down
                   transform=ax.transAxes,
                   ha='center', va='top',
                   fontsize=10, fontweight='bold',  # Slightly smaller font
                   bbox=dict(boxstyle='round,pad=0.5', facecolor='white', edgecolor='gray', alpha=0.8))
        
        # Hide empty subplots
        for idx in range(n_mols, n_rows * mols_per_row):
            row = idx // mols_per_row
            col = idx % mols_per_row
            axes[row, col].axis('off')
        
        # Add title
        fig.suptitle(f'Combined Centrality Analysis - {graph_name}\n'
                    f'Top {top_n} molecules from Betweenness Centrality and Out-Degree',
                    fontsize=16, fontweight='bold', y=0.98)
        
        # Save the image
        output_file = output_dir / f"combined_centrality_molecules_{graph_name}.png"
        plt.tight_layout(rect=[0, 0, 1, 0.96])
        plt.savefig(output_file, dpi=300, bbox_inches='tight', facecolor='white')
        plt.close()
        
        print(f"\nSaved combined centrality molecule grid to {output_file}")
        print(f"  Total molecules: {n_mols}")
        print(f"  Grid layout: {mols_per_row} columns × {n_rows} rows")
        
        # Also save a CSV with the mappings
        csv_data = []
        for smile in all_molecules:
            info = molecule_dict[smile]
            mol_formula = G.nodes[smile].get('molFormula', 'Unknown')
            csv_data.append({
                'Label': info['label'],
                'Formula': mol_formula,
                'SMILES': smile,
                'Betweenness_Rank': info['betweenness_rank'] if info['betweenness_rank'] else '',
                'Betweenness_Pathways': f"{info['betweenness_value']:.0f}" if info['betweenness_value'] else '',
                'Out_Degree_Rank': info['out_degree_rank'] if info['out_degree_rank'] else '',
                'Out_Degree_Value': info['out_degree_value'] if info['out_degree_value'] else ''
            })
        
        csv_file = output_dir / f"combined_centrality_molecules_{graph_name}.csv"
        pd.DataFrame(csv_data).to_csv(csv_file, index=False)
        print(f"Saved molecule mapping to {csv_file}")
        
        # Generate individual SVG files with transparent backgrounds for each molecule
        print(f"\nGenerating SVG images with transparent backgrounds...")
        svg_dir = output_dir / "molecule_svgs"
        svg_dir.mkdir(exist_ok=True, parents=True)
        
        svg_count = 0
        for smile in all_molecules:
            try:
                info = molecule_dict[smile]
                label = info['label']
                mol_formula = G.nodes[smile].get('molFormula', 'Unknown')
                
                # Generate molecule images using standardized renderer
                safe_formula = mol_formula.replace('/', '_').replace('\\', '_')
                svg_path = svg_dir / f"molecule_{label}_{safe_formula}.svg"
                
                result = generate_molecule_image(smile, svg_path)
                
                if result:
                    transparent_path, white_path = result
                    # Both files are already saved with _transparent and _white suffixes
                    svg_count += 2  # Count both files
                    print(f"  ✓ Saved: molecule_{label}_{safe_formula}_transparent.svg and _white.svg")
                else:
                    print(f"  ✗ Failed to generate SVG for molecule {label}")
                    
            except Exception as e:
                print(f"  ✗ Error generating SVG for molecule {label}: {e}")
                continue
        
        print(f"\n✓ Generated {svg_count} SVG files in {svg_dir}")
        
        return output_file
        
    except Exception as e:
        print(f"Error creating combined centrality molecule grid: {e}")
        import traceback
        traceback.print_exc()
        return None
