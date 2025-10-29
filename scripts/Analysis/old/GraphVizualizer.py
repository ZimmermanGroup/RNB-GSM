import networkx as nx
import matplotlib
matplotlib.use('Agg')  # Use non-interactive backend - no display windows
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.offsetbox import OffsetImage, AnnotationBbox
from networkx.drawing.nx_pydot import pydot_layout
import os
from pathlib import Path
from rdkit import Chem
from rdkit.Chem import Draw, rdMolDescriptors
from PIL import Image
from io import BytesIO
import numpy as np
from collections import defaultdict

class ExtractedGraphVisualizer:
    """
    Visualizer for extracted graphs from GraphFormation.py with two modes:
    1. All connections - shows complete network
    2. Optimal pathways - shows only lowest energy pathways
    """
    
    def __init__(self, graph, mol_name, output_dir):
        """
        Initialize the visualizer.
        
        Args:
            graph (nx.DiGraph): The extracted graph to visualize
            mol_name (str): Name of the root molecule
            output_dir (Path): Directory to save visualizations
        """
        self.graph = graph
        self.mol_name = mol_name
        self.output_dir = Path(output_dir)
        self.output_dir.mkdir(exist_ok=True)
        
        # Create both graph versions
        self.full_graph = graph.copy()
        self.optimal_graph = self._create_optimal_pathway_graph()
        
    def _create_optimal_pathway_graph(self):
        """
        Create a graph with only optimal (lowest Ea) pathways.
        For each node, keep only the incoming edge with lowest activation energy.
        """
        optimal_graph = nx.DiGraph()
        
        # Add all nodes with their attributes
        for node, attrs in self.graph.nodes(data=True):
            optimal_graph.add_node(node, **attrs)
        
        # For each node, find the best parent (lowest Ea)
        for node in self.graph.nodes():
            if self.graph.in_degree(node) == 0:  # Root node, no parents
                continue
                
            best_parent = None
            best_ea = float('inf')
            best_edge_attrs = {}
            
            # Check all incoming edges to find the one with lowest Ea
            for parent in self.graph.predecessors(node):
                edge_attrs = self.graph.edges[parent, node]
                ea_value = edge_attrs.get('Ea', float('inf'))
                
                # Handle 'N/A' values
                if ea_value == 'N/A':
                    ea_value = float('inf')
                
                try:
                    ea_float = float(ea_value)
                    if ea_float < best_ea:
                        best_ea = ea_float
                        best_parent = parent
                        best_edge_attrs = edge_attrs.copy()
                except (ValueError, TypeError):
                    continue
            
            # Add the optimal edge
            if best_parent is not None:
                optimal_graph.add_edge(best_parent, node, **best_edge_attrs)
        
        return optimal_graph
    
    def _create_molecule_image(self, smile, node_attrs):
        """
        Create an image of a molecule with radical highlighting.
        
        Args:
            smile (str): SMILES string
            node_attrs (dict): Node attributes containing molecule info
            
        Returns:
            PIL.Image: Molecule image
        """
        try:
            mol = Chem.MolFromSmiles(smile)
            if mol is None:
                return self._create_placeholder_image()
            
            # Generate the image
            img = Draw.MolToImage(mol, size=(300, 300))
            
            # Check if molecule is a radical
            is_radical = any(atom.GetNumRadicalElectrons() > 0 for atom in mol.GetAtoms())
            
            if is_radical:
                # Convert to RGBA and add yellow background for radicals
                img = img.convert("RGBA")
                # Create yellow background
                yellow_bg = Image.new("RGBA", img.size, (255, 255, 0, 180))
                img = Image.alpha_composite(yellow_bg, img)
            
            return img
            
        except Exception as e:
            print(f"Error creating image for {smile}: {e}")
            return self._create_placeholder_image()
    
    def _create_placeholder_image(self):
        """Create a placeholder image for molecules that can't be rendered."""
        img = Image.new("RGB", (300, 300), (200, 200, 200))
        return img
    
    def _calculate_layout_positions(self, graph):
        """
        Calculate node positions with improved layout for better visualization.
        """
        try:
            pos = pydot_layout(graph, prog='dot')
        except:
            # Fallback to hierarchical layout if pydot fails
            pos = nx.spring_layout(graph, k=3, iterations=50)
        
        # Group nodes by iteration level
        nodes_by_iteration = defaultdict(list)
        for node, attrs in graph.nodes(data=True):
            iteration = attrs.get('iteration', 0)
            nodes_by_iteration[iteration].append(node)
        
        # Improve positioning for each iteration level
        for iteration in sorted(nodes_by_iteration.keys()):
            nodes = nodes_by_iteration[iteration]
            
            if len(nodes) <= 1:
                continue
                
            # Calculate base Y position for this iteration
            if iteration == 0:
                base_y = max(pos[n][1] for n in nodes) if nodes else 0
            else:
                prev_nodes = nodes_by_iteration.get(iteration - 1, [])
                if prev_nodes:
                    base_y = min(pos[n][1] for n in prev_nodes) - 150
                else:
                    base_y = -iteration * 150
            
            # Stagger nodes at the same iteration level
            for i, node in enumerate(nodes):
                x_offset = (i - len(nodes)/2) * 100  # Spread nodes horizontally
                y_stagger = 20 * ((-1) ** i)  # Alternate up/down staggering
                
                pos[node] = (pos[node][0] + x_offset, base_y + y_stagger)
        
        return pos
    
    def _get_edge_color_and_width(self, edge_attrs, graph_type='full'):
        """
        Determine edge color and width based on edge attributes.
        
        Args:
            edge_attrs (dict): Edge attributes
            graph_type (str): 'full' or 'optimal'
            
        Returns:
            tuple: (color, width, style)
        """
        reaction_type = edge_attrs.get('reaction_type', 'unknown')
        ea_value = edge_attrs.get('Ea', 'N/A')
        
        if graph_type == 'optimal':
            # All edges in optimal graph are primary pathways
            return 'red', 3, 'solid'
        
        # Color coding for full graph
        if reaction_type == 'optimal_pathway':
            return 'red', 3, 'solid'
        elif reaction_type == 'alternative_pathway':
            return 'blue', 1.5, 'dashed'
        else:
            return 'gray', 1, 'dotted'
    
    def _format_edge_label(self, edge_attrs):
        """
        Format edge label with only activation energy information.
        
        Args:
            edge_attrs (dict): Edge attributes
            
        Returns:
            str: Formatted label showing only Ea
        """
        ea = edge_attrs.get('Ea', 'N/A')
        
        try:
            if ea != 'N/A':
                return f"{float(ea):.1f}"  # Just the number, e.g., "45.2"
            else:
                return "N/A"
        except (ValueError, TypeError):
            return str(ea) if ea != 'N/A' else "N/A"
    
    def visualize_full_network(self, save_path=None, show_images=True, show_edge_labels=True):
        """
        Visualize the complete network with all connections.
        
        Args:
            save_path (str): Path to save the visualization
            show_images (bool): Whether to show molecule images
            show_edge_labels (bool): Whether to show edge labels
        """
        return self._visualize_graph(
            self.full_graph, 
            "Complete Network", 
            save_path or f"{self.mol_name}_complete_network.png",
            show_images, 
            show_edge_labels,
            'full'
        )
    
    def visualize_optimal_pathways(self, save_path=None, show_images=True, show_edge_labels=True):
        """
        Visualize only the optimal (lowest energy) pathways.
        
        Args:
            save_path (str): Path to save the visualization
            show_images (bool): Whether to show molecule images
            show_edge_labels (bool): Whether to show edge labels
        """
        return self._visualize_graph(
            self.optimal_graph, 
            "Optimal Pathways (Lowest Energy)", 
            save_path or f"{self.mol_name}_optimal_pathways.png",
            show_images, 
            show_edge_labels,
            'optimal'
        )
    
    def _visualize_graph(self, graph, title_suffix, save_filename, show_images, show_edge_labels, graph_type):
        """
        Core visualization method for both graph types.
        """
        if len(graph.nodes()) == 0:
            print(f"Warning: Empty graph for {self.mol_name}")
            return
        
        # Calculate layout
        pos = self._calculate_layout_positions(graph)
        
        # Calculate figure size based on graph complexity
        num_nodes = len(graph.nodes())
        num_iterations = len(set(attrs.get('iteration', 0) for _, attrs in graph.nodes(data=True)))
        
        width = max(20, num_nodes * 4)
        height = max(12, num_iterations * 8)
        figsize = (width, height)
        
        # Create the plot
        plt.figure(figsize=figsize)
        title = f"{self.mol_name} - {title_suffix}"
        plt.title(title, fontsize=min(150, width*8), pad=50)
        
        # Create legend
        legend_patches = []
        if graph_type == 'full':
            legend_patches.extend([
                mpatches.Patch(color='red', label='Optimal Pathway'),
                mpatches.Patch(color='blue', label='Alternative Pathway'),
                mpatches.Patch(color='yellow', label='Free Radical')
            ])
        else:
            legend_patches.extend([
                mpatches.Patch(color='red', label='Optimal Pathway'),
                mpatches.Patch(color='yellow', label='Free Radical')
            ])
        
        plt.legend(handles=legend_patches, prop={'size': min(100, width*5)}, loc='upper right')
        
        ax = plt.gca()
        ax.set_xticks([])
        ax.set_yticks([])
        
        # Draw edges with different styles
        for source, target, edge_attrs in graph.edges(data=True):
            edge_color, edge_width, edge_style = self._get_edge_color_and_width(edge_attrs, graph_type)
            
            if edge_style == 'dashed':
                nx.draw_networkx_edges(graph, pos, [(source, target)], 
                                     edge_color=edge_color, width=edge_width, 
                                     style='dashed', alpha=0.7)
            else:
                nx.draw_networkx_edges(graph, pos, [(source, target)], 
                                     edge_color=edge_color, width=edge_width, alpha=0.8)
        
        # Draw edge labels if requested (simplified to show only Ea)
        if show_edge_labels:
            try:
                edge_labels = {}
                valid_edges = 0
                
                for source, target, edge_attrs in graph.edges(data=True):
                    # Only add labels for edges where both nodes exist in position data
                    if source in pos and target in pos:
                        ea = edge_attrs.get('Ea', 'N/A')
                        
                        # Format only Ea value
                        if ea != 'N/A':
                            try:
                                edge_labels[(source, target)] = f"{float(ea):.1f}"
                            except (ValueError, TypeError):
                                edge_labels[(source, target)] = str(ea)
                        else:
                            edge_labels[(source, target)] = "N/A"
                        
                        valid_edges += 1
                
                # Only show edge labels if not too many (to avoid clutter)
                if valid_edges <= 25:
                    nx.draw_networkx_edge_labels(graph, pos, edge_labels, 
                                           font_size=max(12, min(20, width//4)), 
                                           font_weight='bold')
                    print(f"Drew {valid_edges} edge labels (Ea only)")
                else:
                    print(f"Skipping edge labels ({valid_edges} edges - too many for clear display)")
                
            except ValueError as e:
                print(f"Warning: Could not draw edge labels due to positioning error: {e}")
                print("Continuing without edge labels...")
            except Exception as e:
                print(f"Error drawing edge labels: {e}")
        
        # Draw nodes (will be covered by images if show_images=True)
        node_colors = []
        for node, attrs in graph.nodes(data=True):
            iteration = attrs.get('iteration', 0)
            if iteration == 0:
                node_colors.append('lightgreen')  # Root molecules
            else:
                node_colors.append('lightblue')   # Products
        
        nx.draw_networkx_nodes(graph, pos, node_color=node_colors, 
                             node_size=8000, node_shape="s", alpha=0.3)
        
        # Add molecule images and labels
        if show_images:
            for node, (x, y) in pos.items():
                node_attrs = graph.nodes[node]
                
                # Create and add molecule image
                img = self._create_molecule_image(node, node_attrs)
                imagebox = OffsetImage(img, zoom=0.8)
                ab = AnnotationBbox(imagebox, (x, y), frameon=False)
                ax.add_artist(ab)
                
                # Add text labels
                formula = node_attrs.get('molFormula', 'Unknown')
                delta_e = node_attrs.get('deltaE', 'N/A')

                # Format delta E
                delta_e_str = f"ΔE: {delta_e}" if delta_e != 'N/A' else "ΔE: N/A"

                # Add labels above and below the image
                ax.text(x, y + 100, delta_e_str, ha='center', va='bottom', 
                       fontsize=min(30, width*2), color='black', weight='bold',
                       bbox=dict(boxstyle="round,pad=0.3", facecolor="white", alpha=0.8))

                # Simplified node label - only molecular formula
                ax.text(x, y - 100, formula, 
                       ha='center', va='top', fontsize=min(30, width*2), 
                       color='black', weight='bold',
                       bbox=dict(boxstyle="round,pad=0.3", facecolor="white", alpha=0.8))
        
        # Save the figure
        save_path = self.output_dir / save_filename
        plt.savefig(save_path, bbox_inches='tight', dpi=300, facecolor='white')
        plt.close()  # Close figure to free memory
        
        print(f"Saved {graph_type} visualization to {save_path}")
        return save_path
    
    def create_comparison_view(self, save_path=None):
        """
        Create a side-by-side comparison of full network vs optimal pathways.
        """
        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(40, 20))
        
        # Calculate layout (use the same for both)
        pos = self._calculate_layout_positions(self.full_graph)
        
        # Plot full network
        plt.sca(ax1)
        ax1.set_title(f"{self.mol_name} - Complete Network", fontsize=80)
        self._plot_single_graph(self.full_graph, pos, ax1, 'full', show_images=False)
        
        # Plot optimal pathways
        plt.sca(ax2)
        ax2.set_title(f"{self.mol_name} - Optimal Pathways", fontsize=80)
        self._plot_single_graph(self.optimal_graph, pos, ax2, 'optimal', show_images=False)
        
        plt.tight_layout()
        
        save_path = save_path or self.output_dir / f"{self.mol_name}_comparison.png"
        plt.savefig(save_path, bbox_inches='tight', dpi=300, facecolor='white')
        plt.close()  # Close figure to free memory
        
        print(f"Saved comparison visualization to {save_path}")
        return save_path
    
    def _plot_single_graph(self, graph, pos, ax, graph_type, show_images=True):
        """Helper method for plotting a single graph on a given axes."""
        ax.set_xticks([])
        ax.set_yticks([])
        
        # Draw edges
        for source, target, edge_attrs in graph.edges(data=True):
            edge_color, edge_width, edge_style = self._get_edge_color_and_width(edge_attrs, graph_type)
            
            if edge_style == 'dashed':
                nx.draw_networkx_edges(graph, pos, [(source, target)], 
                                     edge_color=edge_color, width=edge_width, 
                                     style='dashed', alpha=0.7, ax=ax)
            else:
                nx.draw_networkx_edges(graph, pos, [(source, target)], 
                                     edge_color=edge_color, width=edge_width, alpha=0.8, ax=ax)
        
        # Draw nodes
        node_colors = []
        for node, attrs in graph.nodes(data=True):
            iteration = attrs.get('iteration', 0)
            if iteration == 0:
                node_colors.append('lightgreen')
            else:
                node_colors.append('lightblue')
        
        nx.draw_networkx_nodes(graph, pos, node_color=node_colors, 
                             node_size=4000, node_shape="s", alpha=0.6, ax=ax)
        
        # Add simple labels instead of images for comparison view
        labels = {}
        for node, attrs in graph.nodes(data=True):
            formula = attrs.get('molFormula', 'Unknown')
            iteration = attrs.get('iteration', 0)
            labels[node] = f"{formula}\n(i{iteration})"
        
        nx.draw_networkx_labels(graph, pos, labels, font_size=20, ax=ax)
    
    def generate_analysis_report(self):
        """
        Generate a text report comparing the full and optimal graphs.
        """
        report = []
        report.append(f"Graph Analysis Report for {self.mol_name}")
        report.append("=" * 50)
        
        # Basic statistics
        report.append(f"\nFull Network Statistics:")
        report.append(f"  Nodes: {len(self.full_graph.nodes())}")
        report.append(f"  Edges: {len(self.full_graph.edges())}")
        
        report.append(f"\nOptimal Pathway Statistics:")
        report.append(f"  Nodes: {len(self.optimal_graph.nodes())}")
        report.append(f"  Edges: {len(self.optimal_graph.edges())}")
        
        # Iteration distribution
        full_iter_dist = defaultdict(int)
        optimal_iter_dist = defaultdict(int)
        
        for _, attrs in self.full_graph.nodes(data=True):
            iteration = attrs.get('iteration', 0)
            full_iter_dist[iteration] += 1
            
        for _, attrs in self.optimal_graph.nodes(data=True):
            iteration = attrs.get('iteration', 0)
            optimal_iter_dist[iteration] += 1
        
        report.append(f"\nIteration Distribution (Full Graph):")
        for iteration in sorted(full_iter_dist.keys()):
            report.append(f"  Iteration {iteration}: {full_iter_dist[iteration]} nodes")
        
        # Cross-source connections
        cross_connections = 0
        for node in self.full_graph.nodes():
            sources = set()
            for pred in self.full_graph.predecessors(node):
                source = self.full_graph.nodes[pred].get('source_name', 'Unknown')
                if source != 'Unknown':
                    sources.add(source)
            if len(sources) > 1:
                cross_connections += 1
        
        report.append(f"\nCross-source connections: {cross_connections}")
        
        # Save report
        report_path = self.output_dir / f"{self.mol_name}_analysis_report.txt"
        with open(report_path, 'w') as f:
            f.write('\n'.join(report))
        
        print(f"Analysis report saved to {report_path}")
        return report_path

# Convenience function for batch processing
def visualize_extracted_graphs(graphs_dict, output_base_dir):
    """
    Visualize multiple extracted graphs.
    
    Args:
        graphs_dict (dict): Dictionary mapping molecule names to their graphs
        output_base_dir (Path): Base directory for all outputs
    """
    output_base_dir = Path(output_base_dir)
    output_base_dir.mkdir(exist_ok=True)
    
    for mol_name, graph in graphs_dict.items():
        print(f"\nProcessing visualizations for {mol_name}...")
        
        mol_output_dir = output_base_dir / f"{mol_name}_visualizations"
        visualizer = ExtractedGraphVisualizer(graph, mol_name, mol_output_dir)
        
        # Create all visualization types
        # visualizer.visualize_full_network()
        visualizer.visualize_optimal_pathways()
        visualizer.create_comparison_view()
        visualizer.generate_analysis_report()
        
        print(f"Completed visualizations for {mol_name}")

# Example usage
if __name__ == "__main__":
    # Example usage with your extracted graphs
    # extracted_graphs = extract_individual_graphs_from_combined(combined_graph, root_molecules, graphs_dir, timestamp)
    # visualize_extracted_graphs(extracted_graphs, Path("visualization_outputs"))
    pass