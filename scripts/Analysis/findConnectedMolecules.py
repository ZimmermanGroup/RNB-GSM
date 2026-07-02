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
from rnets import parser
from rnets import plotter
from rnets.struct import Network, Compound, Reaction
from rnets.addons.colorbar import ColorbarCfg 
from rnets.chemistry import ChemCfg
from rnets.colors.colorschemes import PLASMA
from rnets.plotter.utils import GraphCfg, EdgeCfg, NodeCfg
import subprocess
import graphviz

# Import standardized molecule renderer
from molecule_renderer import generate_molecule_image as _generate_std_molecule_image

def _svg_to_png(svg_path: Path, png_path: Path, width: int = 250, height: int = 250) -> bool:
    """
    Convert SVG file to PNG using cairosvg or inkscape.
    
    Args:
        svg_path: Path to input SVG file
        png_path: Path to output PNG file
        width: Width of output PNG
        height: Height of output PNG
        
    Returns:
        bool: True if conversion successful, False otherwise
    """
    try:
        # Try cairosvg first (faster)
        import cairosvg
        cairosvg.svg2png(
            url=str(svg_path),
            write_to=str(png_path),
            output_width=width,
            output_height=height
        )
        return True
    except ImportError:
        # Fallback to inkscape if available
        try:
            subprocess.run([
                'inkscape',
                '--export-type=png',
                f'--export-width={width}',
                f'--export-height={height}',
                '--export-filename=' + str(png_path),
                str(svg_path)
            ], check=True, capture_output=True)
            return True
        except (subprocess.CalledProcessError, FileNotFoundError):
            # Last resort: use RDKit to generate PNG directly
            try:
                mol = Chem.MolFromSmiles(Chem.MolToSmiles(Chem.MolFromSmiles('')))
                return False
            except:
                return False

def generate_molecule_image(smile: str, output_path: Path, img_size=(200, 200), use_indigo=True, transparent=False, format='svg') -> str:
    """
    Generate a publication-quality 2D structure image for a molecule from its SMILES string.
    
    This function now uses the standardized molecule_renderer module for consistent rendering,
    with optional PNG conversion for GraphViz compatibility.
    
    Args:
        smile: SMILES string of the molecule
        output_path: Path to save the image
        img_size: Tuple of (width, height) - used for PNG conversion
        use_indigo: DEPRECATED - kept for backward compatibility
        transparent: If True, use transparent background; if False, use white background
        format: 'svg' or 'png' - output format (PNG for GraphViz compatibility)
        
    Returns:
        str: Path to the generated image file
    """
    try:
        # Use the standardized renderer which creates both transparent and white SVGs
        result = _generate_std_molecule_image(smile, output_path)
        
        if result is None:
            # Fallback to RDKit direct rendering
            return _fallback_rdkit_render(smile, output_path, img_size, transparent, format)
        
        transparent_svg_path, white_svg_path = result
        
        # Select the appropriate SVG based on transparency preference
        source_svg = transparent_svg_path if transparent else white_svg_path
        
        # If PNG format is requested (for GraphViz), convert SVG to PNG
        if format == 'png':
            png_path = Path(str(output_path).replace('.svg', '.png'))
            if _svg_to_png(Path(source_svg), png_path, width=img_size[0], height=img_size[1]):
                # Clean up SVG files
                try:
                    if os.path.exists(transparent_svg_path):
                        os.unlink(transparent_svg_path)
                    if os.path.exists(white_svg_path):
                        os.unlink(white_svg_path)
                except:
                    pass
                return str(png_path)
            else:
                # SVG-to-PNG conversion failed, fallback to RDKit PNG
                return _fallback_rdkit_render(smile, output_path, img_size, transparent, format)
        else:
            # Return SVG path
            if str(output_path).endswith('.svg'):
                final_path = output_path
            else:
                final_path = Path(str(output_path).replace('.png', '.svg'))
            
            # Copy the appropriate SVG to final path
            if source_svg != str(final_path):
                import shutil
                shutil.copy(source_svg, final_path)
                # Clean up the original files
                try:
                    if os.path.exists(transparent_svg_path):
                        os.unlink(transparent_svg_path)
                    if os.path.exists(white_svg_path):
                        os.unlink(white_svg_path)
                except:
                    pass
            
            return str(final_path)
            
    except Exception as e:
        print(f"  ⚠️  Error generating molecule image: {e}")
        return _fallback_rdkit_render(smile, output_path, img_size, transparent, format)


def _fallback_rdkit_render(smile: str, output_path: Path, img_size=(200, 200), transparent=False, format='svg') -> str:
    """
    Fallback rendering using RDKit directly when standardized renderer fails.
    """
    try:
        mol = Chem.MolFromSmiles(smile)
        if mol is None:
            return None
        
        # Generate 2D coordinates
        AllChem.Compute2DCoords(mol)
        
        if format == 'png':
            # Generate PNG directly
            img = Draw.MolToImage(mol, size=img_size)
            png_path = Path(str(output_path).replace('.svg', '.png'))
            img.save(str(png_path))
            return str(png_path)
        else:
            # Generate SVG
            drawer = Draw.MolDraw2DSVG(img_size[0], img_size[1])
            drawer.DrawMolecule(mol)
            drawer.FinishDrawing()
            svg = drawer.GetDrawingText()
            
            svg_path = Path(str(output_path).replace('.png', '.svg'))
            with open(svg_path, 'w') as f:
                f.write(svg)
            return str(svg_path)
    except Exception as e:
        print(f"  ⚠️  Fallback rendering also failed: {e}")
        return None


def OLD_generate_molecule_image(smile: str, output_path: Path, img_size=(200, 200), use_indigo=True, transparent=False) -> str:
    """
    OLD VERSION - DEPRECATED
    Generate a publication-quality 2D structure image for a molecule from its SMILES string.
    
    This function now uses the standardized molecule_renderer module for consistent rendering.
    Note: img_size parameter is ignored as the standardized renderer uses 800x800.
    
    Args:
        smile: SMILES string of the molecule
        output_path: Path to save the image
        img_size: Tuple of (width, height) - DEPRECATED, kept for backward compatibility
        use_indigo: DEPRECATED - kept for backward compatibility
        transparent: If True, use transparent SVG; if False, use white background SVG
        
    Returns:
        str: Path to the generated image file
    """
    try:
        # Use the standardized renderer which creates both transparent and white SVGs
        result = _generate_std_molecule_image(smile, output_path)
        
        if result is None:
            return None
        
        transparent_path, white_path = result
        
        # Return the appropriate path based on transparency preference
        if transparent:
            # Rename transparent file to match expected output_path
            if str(output_path).endswith('.svg'):
                final_path = output_path
            else:
                final_path = Path(str(output_path).replace('.png', '.svg'))
            
            # If the transparent path is different from output_path, copy it
            if transparent_path != str(final_path):
                import shutil
                shutil.copy(transparent_path, final_path)
                # Clean up the original files if they're different
                try:
                    if os.path.exists(transparent_path):
                        os.unlink(transparent_path)
                    if os.path.exists(white_path):
                        os.unlink(white_path)
                except:
                    pass
            
            return str(final_path)
        else:
            # Use white background version
            if str(output_path).endswith('.svg'):
                final_path = output_path
            else:
                final_path = Path(str(output_path).replace('.png', '.svg'))
            
            # If the white path is different from output_path, copy it
            if white_path != str(final_path):
                import shutil
                shutil.copy(white_path, final_path)
                # Clean up the original files if they're different
                try:
                    if os.path.exists(transparent_path):
                        os.unlink(transparent_path)
                    if os.path.exists(white_path):
                        os.unlink(white_path)
                except:
                    pass
            
            return str(final_path)
            
    except Exception as e:
        print(f"  ⚠️  Error generating molecule image: {e}")
        # Fallback to RDKit rendering
        try:
            mol = Chem.MolFromSmiles(smile)
            if mol is None:
                return None
            
            # Generate 2D coordinates
            AllChem.Compute2DCoords(mol)
            
            # Create the image
            img = Draw.MolToImage(mol, size=img_size)
            
            # Save the image
            img.save(output_path)
            return str(output_path)
        except Exception as fallback_error:
            print(f"  ⚠️  Fallback RDKit rendering also failed: {fallback_error}")
            return None


def export_transparent_molecule_svgs(smile_to_node_id: Dict, G: nx.DiGraph, 
                                      output_path: Path, prefix: str = ""):
    """
    Export individual molecule images as transparent SVG files with iteration labels using standardized renderer.
    Separates predecessors, target, and successors into different folders.
    
    Args:
        smile_to_node_id: Dictionary mapping SMILES to node IDs
        G: NetworkX graph containing molecule data
        output_path: Base output directory
        prefix: Prefix for the output folder (e.g., "Cl_" or "OH_")
    """
    import re
    
    # Create main directory for transparent SVG molecules
    svg_main_dir = output_path / "transparent_molecule_svgs"
    svg_main_dir.mkdir(exist_ok=True)
    
    # Create subdirectories for predecessors, target, and successors
    pred_dir = svg_main_dir / "predecessors"
    target_dir = svg_main_dir / "target"
    succ_dir = svg_main_dir / "successors"
    pred_dir.mkdir(exist_ok=True)
    target_dir.mkdir(exist_ok=True)
    succ_dir.mkdir(exist_ok=True)
    
    print(f"\nExporting transparent molecule SVGs to {svg_main_dir}...")
    
    exported_count = {'predecessors': 0, 'target': 0, 'successors': 0}
    
    for smile, node_id in smile_to_node_id.items():
        try:
            # Get molecule data from graph
            if smile not in G.nodes:
                continue
                
            attrs = G.nodes[smile]
            formula = attrs.get('formula', 'Unknown')
            iteration = attrs.get('iteration', 'Unknown')
            
            # Determine which directory to use based on node_id prefix
            if node_id.startswith('pred_'):
                svg_dir = pred_dir
                category = 'predecessors'
            elif node_id.startswith('target_'):
                svg_dir = target_dir
                category = 'target'
            elif node_id.startswith('succ_'):
                svg_dir = succ_dir
                category = 'successors'
            else:
                svg_dir = svg_main_dir  # fallback
                category = 'other'
            
            # Create safe filename
            safe_formula = re.sub(r'[^\w\-]', '_', formula)
            svg_filename = f"{node_id}_{safe_formula}_Iter{iteration}.svg"
            svg_path = svg_dir / svg_filename
            
            # Use standardized renderer to generate molecule images
            result = _generate_std_molecule_image(smile, svg_path)
            
            if result:
                transparent_path, white_path = result
                # We want to keep the transparent version with our custom filename
                # The standardized renderer creates files with _transparent and _white suffixes
                # We need to rename the transparent one to match our naming convention
                import shutil
                expected_transparent = svg_path.parent / f"{svg_path.stem}_transparent.svg"
                if expected_transparent.exists() and expected_transparent != svg_path:
                    shutil.move(expected_transparent, svg_path)
                    # Clean up the white background version
                    expected_white = svg_path.parent / f"{svg_path.stem}_white.svg"
                    if expected_white.exists():
                        os.unlink(expected_white)
                
                if category in exported_count:
                    exported_count[category] += 1
            else:
                print(f"  Warning: Could not export {formula}")
            
        except Exception as e:
            print(f"  Warning: Could not export {formula}: {str(e)}")
            continue
    
    print(f"Successfully exported transparent molecule SVGs:")
    print(f"  Predecessors: {exported_count['predecessors']}")
    print(f"  Target: {exported_count['target']}")
    print(f"  Successors: {exported_count['successors']}")
    return svg_main_dir


def create_edge_legend(output_path: Path, suffix: str = ""):

    """
    Create a matplotlib-based legend for edge color coding.
    
    Args:
        output_path: Directory to save the legend image
        suffix: Suffix for the filename (e.g., "_with_images" or "_text_only")
    """
    import matplotlib
    matplotlib.use('Agg')  # Use non-interactive backend to avoid macOS GUI issues
    import matplotlib.pyplot as plt
    import matplotlib.patches as mpatches
    
    # Create figure with just the legend
    fig, ax = plt.subplots(figsize=(5, 2.5))
    ax.axis('off')
    
    # Define color patches for the legend (only 0-20 range)
    green_patch = mpatches.Patch(color='#4caf50', label='0-10 kcal/mol (Low barrier)')
    orange_patch = mpatches.Patch(color='#ff9800', label='10-15 kcal/mol (Medium barrier)')
    red_patch = mpatches.Patch(color='#f44336', label='15-20 kcal/mol (High barrier)')
    
    # Create legend
    legend = ax.legend(handles=[green_patch, orange_patch, red_patch],
                      loc='center',
                      fontsize=14,
                      title='Activation Energy (Ea)',
                      title_fontsize=16,
                      frameon=True,
                      fancybox=True,
                      shadow=True)
    
    # Save the legend
    legend_file = output_path / f"edge_color_legend{suffix}.png"
    plt.savefig(str(legend_file), bbox_inches='tight', dpi=200, facecolor='white')
    plt.close()
    
    print(f"Saved edge color legend to {legend_file}")

def create_hierarchical_graph(G: nx.DiGraph, target_node: str, result: Dict, 
                              output_path: Path, depth: int = 1, use_images: bool = True):
    """
    Create a hierarchical graph visualization with target at center,
    predecessors above organized by iteration, and successors below.
    
    Args:
        G: NetworkX graph
        target_node: SMILES string of target molecule
        result: Result dictionary from find_connected_molecules
        output_path: Path to save outputs
        depth: Connection depth
        use_images: If True, use molecular structure images; if False, use text-only labels
    """
    # Initialize Indigo renderer if using images
    if use_images:
        try:
            from indigo import Indigo
            from indigo.renderer import IndigoRenderer
            indigo = Indigo()
            renderer = IndigoRenderer(indigo)
            indigo.setOption('render-output-format', 'png')
            indigo.setOption('render-background-color', '1.0, 1.0, 1.0')
            indigo.setOption('render-image-size', 200, 200)
            indigo.setOption('render-margins', 10, 10)
            indigo.setOption('render-stereo-style', 'none')
            indigo.setOption('render-label-mode', 'hetero')
            indigo.setOption('render-coloring', True)
        except ImportError:
            print("Warning: Indigo not available, falling back to text-only mode")
            use_images = False
    
    # Create directory for molecule images (only if using images)
    img_dir = output_path / "molecule_images"
    if use_images:
        img_dir.mkdir(exist_ok=True)
    
    # Create a new directed graph for visualization
    graph_type = "with_images" if use_images else "text_only"
    dot = graphviz.Digraph(comment=f'Hierarchical Reaction Network ({graph_type})')
    dot.attr(rankdir='TB')  # Top to Bottom layout
    
    # Graph attributes
    dot.attr('graph', 
             splines='ortho',           # Orthogonal edges
             ranksep='1.2',             # Vertical spacing between ranks
             nodesep='0.8',             # Horizontal spacing between nodes
             fontsize='20',             # Font size
             concentrate='false',       # Don't merge edges (keep all pathways visible)
             sep='+0.2',                # Separation for overlapping nodes
             esep='+0.1')               # Separation for edge splines
    
    # Edge attributes for better label positioning
    dot.attr('edge',
             labeldistance='1.5',       # Distance of label from edge
             labelangle='0',            # Angle of label (0 = horizontal)
             decorate='true')           # Attach label close to edge with connecting lines
    
    if use_images:
        dot.attr('node', shape='none', fontsize='14')
    else:
        dot.attr('node', shape='box', style='rounded,filled', fontsize='14')
    
    # Get target attributes
    target_attrs = G.nodes[target_node]
    target_formula = result['target']['formula']
    target_iteration = target_attrs.get('iteration', 'Unknown')
    
    # Color scheme based on iteration
    def get_node_color(iteration):
        """Return color based on iteration level"""
        colors = ['#e8f5e9', '#c8e6c9', '#a5d6a7', '#81c784', '#66bb6a', '#4caf50']
        try:
            iter_int = int(iteration)
            return colors[min(iter_int, len(colors)-1)]
        except:
            return '#f5f5f5'
    
    # Color scheme for edges based on Ea (activation energy) values
    def get_edge_color(ea_value):
        """
        Return edge color based on Ea (activation energy) value.
        
        Color coding:
        - 0-10 kcal/mol: Green (#4caf50) - Low barrier, favorable
        - 10-15 kcal/mol: Orange (#ff9800) - Medium barrier
        - 15-20 kcal/mol: Red (#f44336) - High barrier
        - >20 or Unknown: Gray (#9e9e9e) - Very high or unknown
        
        Args:
            ea_value: Ea value (can be float, string, or 'Unknown'/'N/A')
            
        Returns:
            str: Hex color code for the edge
        """
        try:
            # Convert to float if it's a string number
            if isinstance(ea_value, str):
                if ea_value in ('Unknown', 'N/A', ''):
                    return '#9e9e9e'  # Gray for unknown
                ea_float = float(ea_value)
            else:
                ea_float = float(ea_value)
            
            # Color coding based on Ea ranges
            if ea_float < 10.0:
                return '#4caf50'  # Green (0-10)
            elif ea_float < 15.0:
                return '#ff9800'  # Orange (10-15)
            elif ea_float < 20.0:
                return '#f44336'  # Red (15-20)
            else:
                return '#9e9e9e'  # Gray (>20)
                
        except (ValueError, TypeError):
            return '#9e9e9e'  # Gray for any conversion errors
    
    # Organize predecessors - first group by SMILES to find molecules at multiple iterations
    all_predecessors = []
    
    if depth == 1 and result["connections"].get("predecessors"):
        all_predecessors = result["connections"]["predecessors"]
    elif depth > 1 and result["connections"].get("predecessors_by_depth"):
        # Flatten all depth levels into one list
        for depth_level, preds in result["connections"]["predecessors_by_depth"].items():
            all_predecessors.extend(preds)
    
    # Group by SMILES to find all iterations for each molecule
    smile_to_iterations = {}
    for pred in all_predecessors:
        smile = pred['smile']
        # Check if 'all_iterations' field exists (contains comma-separated iterations)
        all_iters_str = pred.get('all_iterations')
        if all_iters_str and all_iters_str != 'N/A':
            # Parse comma-separated iterations
            for iter_str in all_iters_str.split(','):
                iter_str = iter_str.strip()
                try:
                    iter_val = int(iter_str)
                except (ValueError, TypeError):
                    iter_val = iter_str
                if smile not in smile_to_iterations:
                    smile_to_iterations[smile] = set()
                smile_to_iterations[smile].add(iter_val)
        else:
            # Fallback to single iteration field
            iter_val = pred.get('iteration', 'Unknown')
            if smile not in smile_to_iterations:
                smile_to_iterations[smile] = set()
            smile_to_iterations[smile].add(iter_val)
    
    # Debug: Print molecules that appear at multiple iterations
    print("\n[Debug] Predecessors - Molecules at multiple iterations:")
    for smile, iters in smile_to_iterations.items():
        if len(iters) > 1:
            print(f"  SMILES: {smile[:40]}... appears at iterations: {sorted(iters)}")
    
    # Now organize by iteration for layout, but track which molecules appear at multiple iterations
    predecessors_by_iter = {}
    for pred in all_predecessors:
        iter_level = pred.get('iteration', 'Unknown')
        if iter_level not in predecessors_by_iter:
            predecessors_by_iter[iter_level] = []
        predecessors_by_iter[iter_level].append(pred)
    
    # Organize successors - first group by SMILES to find molecules at multiple iterations
    successors_by_iter = {}
    all_successors = []
    
    if depth == 1 and result["connections"].get("successors"):
        all_successors = result["connections"]["successors"]
    elif depth > 1 and result["connections"].get("successors_by_depth"):
        # Flatten all depth levels into one list
        for depth_level, succs in result["connections"]["successors_by_depth"].items():
            all_successors.extend(succs)
    
    # Debug: Print number of successors found
    print(f"\n[Debug] Found {len(all_successors)} total successors from result")
    
    # Group by SMILES to find all iterations for each molecule
    succ_smile_to_iterations = {}
    for succ in all_successors:
        smile = succ['smile']
        # Check if 'all_iterations' field exists (contains comma-separated iterations)
        all_iters_str = succ.get('all_iterations')
        if all_iters_str and all_iters_str != 'N/A':
            # Parse comma-separated iterations
            for iter_str in all_iters_str.split(','):
                iter_str = iter_str.strip()
                try:
                    iter_val = int(iter_str)
                except (ValueError, TypeError):
                    iter_val = iter_str
                if smile not in succ_smile_to_iterations:
                    succ_smile_to_iterations[smile] = set()
                succ_smile_to_iterations[smile].add(iter_val)
        else:
            # Fallback to single iteration field
            iter_val = succ.get('iteration', 'Unknown')
            if smile not in succ_smile_to_iterations:
                succ_smile_to_iterations[smile] = set()
            succ_smile_to_iterations[smile].add(iter_val)
    
    # Debug: Print molecules that appear at multiple iterations
    print("\n[Debug] Successors - Molecules at multiple iterations:")
    for smile, iters in succ_smile_to_iterations.items():
        if len(iters) > 1:
            print(f"  SMILES: {smile[:40]}... appears at iterations: {sorted(iters)}")
    
    # Now organize by iteration for layout
    for succ in all_successors:
        iter_level = succ.get('iteration', 'Unknown')
        if iter_level not in successors_by_iter:
            successors_by_iter[iter_level] = []
        successors_by_iter[iter_level].append(succ)
    
    # Add predecessor nodes organized by primary iteration (above target)
    # But place nodes at their LOWEST iteration level for proper layout
    pred_iterations = sorted(predecessors_by_iter.keys(), key=lambda x: (x != 'Unknown', x))
    node_counter = 0  # Counter to ensure unique node IDs
    smile_to_node_id = {}  # Map SMILES to node IDs (one node per unique SMILES)
    pred_data = []  # Store pred info for edge creation in second pass
    
    # FIRST PASS: Create ONE node per unique SMILES (across all iterations)
    for iter_level in pred_iterations:
        # Create subgraph for this iteration level
        with dot.subgraph() as s:
            s.attr(rank='same')
            
            # Only create nodes for molecules whose LOWEST iteration is this level
            for pred in predecessors_by_iter[iter_level]:
                smile = pred['smile']
                
                # Only create node if not already created
                if smile not in smile_to_node_id:
                    # Get all iterations for this molecule and sort numerically
                    all_iters = smile_to_iterations[smile]
                    
                    # Separate numeric and non-numeric iterations
                    numeric_iters = []
                    non_numeric_iters = []
                    for it in all_iters:
                        try:
                            numeric_iters.append(int(it))
                        except (ValueError, TypeError):
                            non_numeric_iters.append(str(it))
                    
                    # Sort numeric ones and combine
                    numeric_iters.sort()
                    sorted_iters = numeric_iters + sorted(non_numeric_iters)
                    iter_label = ','.join(str(i) for i in sorted_iters)
                    
                    # Debug output
                    if len(sorted_iters) > 1:
                        print(f"  [Multi-Iteration Node] {pred['formula']} at iterations: {iter_label}")
                    
                    # Only create node at lowest iteration
                    min_iter = min(all_iters, key=lambda x: (x == 'Unknown', float('inf') if x == 'Unknown' else x))
                    if min_iter == iter_level:
                        node_id = f"pred_{node_counter}_{smile[:20]}"
                        node_counter += 1
                        
                        # Store mapping (SMILES only, works for all iterations)
                        smile_to_node_id[smile] = node_id
                        
                        if use_images:
                            # Generate molecule image using Indigo
                            img_filename = f"pred_{node_counter}.png"
                            img_path = img_dir / img_filename
                            
                            # Generate image with Indigo
                            try:
                                mol0=Chem.MolFromSmiles(smile)
                                smile = Chem.MolToSmiles(mol0,canonical=True)
                                mol = indigo.loadMolecule(smile)
                                mol.layout()
                                renderer.renderToFile(mol, str(img_path))
                                actual_img_path = img_path
                            except Exception as e:
                                print(f"    Warning: Failed to generate image for {pred['formula']}: {e}")
                                actual_img_path = img_path  # Use the original path (may not exist)
                            
                            # Create HTML label with image and text - INCREASED font sizes
                            html_label = f'''<<TABLE BORDER="0" CELLBORDER="0" CELLSPACING="0" BGCOLOR="#f0f0f0">
                            <TR><TD><IMG SRC="{actual_img_path}"/></TD></TR>
                            <TR><TD><FONT POINT-SIZE="20"><B>{pred['formula']}</B></FONT></TD></TR>
                            <TR><TD><FONT POINT-SIZE="18"><B>Iter: {iter_label}</B></FONT></TD></TR>
                            </TABLE>>'''
                            
                            print(f"    Creating node {node_id} with image: {img_filename}")
                            s.node(node_id, label=html_label)
                        else:
                            # Text-only label (bold formula, light gray background)
                            label = f"{pred['formula']}\\nIter: {iter_label}"
                            print(f"    Creating node {node_id} with label: {label}")
                            s.node(node_id, label=label, fillcolor='#f0f0f0')
                        
                        # Debug output to verify multiple iterations are detected
                        if len(sorted_iters) > 1:
                            print(f"  [Multi-Iteration] {pred['formula']} appears at iterations: {iter_label}")
            
            # Store ALL pred entries for edge creation (multiple edges per node)
            for pred in predecessors_by_iter[iter_level]:
                if pred['smile'] in smile_to_node_id:
                    pred_data.append((smile_to_node_id[pred['smile']], pred))
    
    # SECOND PASS: Create edges now that all nodes are in smile_iter_to_node_id
    for node_id, pred in pred_data:
        # Determine edge target based on "connected_to" field (for depth > 1)
        connected_to_smile = pred.get('connected_to', target_node)
        
        # Check if connected_to is the target or an alternative target instance
        if connected_to_smile == target_node or pred.get('leads_to_iteration'):
            # Direct predecessor of target (or alternative target)
            edge_target = 'target'
        else:
            # Look up intermediate by SMILES only (now one node per SMILES)
            if connected_to_smile in smile_to_node_id:
                edge_target = smile_to_node_id[connected_to_smile]
            else:
                # Intermediate not found, connect to target as fallback
                print(f"    [Warning] Intermediate node {connected_to_smile[:30]} not found for {pred['formula']}, connecting to target")
                edge_target = 'target'
        
        # Debug: Print what values we're using for this edge
        print(f"    [Graph] Creating edge: {pred['formula']} (Iter {pred.get('iteration')}) -> {edge_target}, Ea={pred.get('Ea')}, ΔE={pred.get('deltaE')}")
        
        # Get edge color based on Ea value
        edge_color = get_edge_color(pred.get('Ea'))
        
        # Format Ea value for label
        ea_value = pred.get('Ea')
        if ea_value is not None:
            try:
                edge_label = f"{float(ea_value):.2f}"
            except (ValueError, TypeError):
                edge_label = str(ea_value)
        else:
            edge_label = ''
        
        # Create edge with Ea label and color coding
        dot.edge(node_id, edge_target, label=edge_label, color=edge_color, penwidth='3.0', fontsize='12', fontcolor='black')
    
    # Add target node at center
    if use_images:
        target_img_path = img_dir / "target.png"
        
        # Generate target molecule image using Indigo
        try:
            # target_node is already a SMILES string
            mol0 = Chem.MolFromSmiles(target_node)
            canonical_smiles = Chem.MolToSmiles(mol0, canonical=True)
            target_mol = indigo.loadMolecule(canonical_smiles)
            target_mol.layout()
            renderer.renderToFile(target_mol, str(target_img_path))
            actual_target_img_path = target_img_path
        except Exception as e:
            print(f"    Warning: Failed to generate target image: {e}")
            actual_target_img_path = target_img_path  # Use the original path (may not exist)
        
        target_html_label = f'''<<TABLE BORDER="2" CELLBORDER="0" CELLSPACING="0" BGCOLOR="#fff9c4" COLOR="#f57c00">
        <TR><TD><IMG SRC="{actual_target_img_path}"/></TD></TR>
        <TR><TD><FONT POINT-SIZE="16"><B>{target_formula}</B></FONT></TD></TR>
        <TR><TD><FONT POINT-SIZE="12"><B>Iter: {target_iteration}</B></FONT></TD></TR>
        </TABLE>>'''
        
        dot.node('target', label=target_html_label)
    else:
        target_label = f"{target_formula}\\nIter: {target_iteration}"
        dot.node('target', label=target_label, fillcolor='#fff9c4', 
                 style='rounded,filled,bold', penwidth='3', color='#f57c00')
    
    # Add successor nodes organized by primary iteration (below target)
    succ_iterations = sorted(successors_by_iter.keys(), key=lambda x: (x != 'Unknown', x))
    succ_counter = 0  # Counter to ensure unique node IDs for successors
    succ_smile_to_node_id = {}  # Map SMILES to node IDs (one node per unique SMILES)
    succ_data = []  # Store succ info for edge creation in second pass
    
    # FIRST PASS: Create ONE node per unique SMILES (across all iterations)
    for iter_level in succ_iterations:
        # Create subgraph for this iteration level
        with dot.subgraph() as s:
            s.attr(rank='same')
            
            # Only create nodes for molecules whose LOWEST iteration is this level
            for succ in successors_by_iter[iter_level]:
                smile = succ['smile']
                
                # Only create node if not already created
                if smile not in succ_smile_to_node_id:
                    # Get all iterations for this molecule and sort numerically
                    all_iters = succ_smile_to_iterations[smile]
                    
                    # Separate numeric and non-numeric iterations
                    numeric_iters = []
                    non_numeric_iters = []
                    for it in all_iters:
                        try:
                            numeric_iters.append(int(it))
                        except (ValueError, TypeError):
                            non_numeric_iters.append(str(it))
                    
                    # Sort numeric ones and combine
                    numeric_iters.sort()
                    sorted_iters = numeric_iters + sorted(non_numeric_iters)
                    iter_label = ','.join(str(i) for i in sorted_iters)
                    
                    # Debug output
                    if len(sorted_iters) > 1:
                        print(f"  [Multi-Iteration Node] {succ['formula']} at iterations: {iter_label}")
                    
                    # Only create node at lowest iteration
                    min_iter = min(all_iters, key=lambda x: (x == 'Unknown', float('inf') if x == 'Unknown' else x))
                    if min_iter == iter_level:
                        node_id = f"succ_{succ_counter}_{smile[:20]}"
                        succ_counter += 1
                        
                        # Store mapping (SMILES only)
                        succ_smile_to_node_id[smile] = node_id
                        
                        if use_images:
                            # Generate molecule image using Indigo
                            img_filename = f"succ_{succ_counter}.png"
                            img_path = img_dir / img_filename
                            
                            # Generate image with Indigo
                            try:
                                mol0=Chem.MolFromSmiles(smile)
                                smile = Chem.MolToSmiles(mol0,canonical=True)
                                mol = indigo.loadMolecule(smile)
                                mol.layout()
                                renderer.renderToFile(mol, str(img_path))
                                actual_img_path = img_path
                            except Exception as e:
                                print(f"    Warning: Failed to generate image for {succ['formula']}: {e}")
                                actual_img_path = img_path  # Use the original path (may not exist)
                            
                            # Create HTML label with image and text (light gray background, bold formula and iter)
                            html_label = f'''<<TABLE BORDER="0" CELLBORDER="0" CELLSPACING="0" BGCOLOR="#f0f0f0">
                            <TR><TD><IMG SRC="{actual_img_path}"/></TD></TR>
                            <TR><TD><FONT POINT-SIZE="14"><B>{succ['formula']}</B></FONT></TD></TR>
                            <TR><TD><FONT POINT-SIZE="12"><B>Iter: {iter_label}</B></FONT></TD></TR>
                            </TABLE>>'''
                            
                            print(f"    Creating node {node_id} with image: {img_filename}")
                            s.node(node_id, label=html_label)
                        else:
                            # Text-only label (bold formula, light gray background)
                            label = f"{succ['formula']}\\nIter: {iter_label}"
                            print(f"    Creating node {node_id} with label: {label}")
                            s.node(node_id, label=label, fillcolor='#f0f0f0')
                        
                        # Debug output to verify multiple iterations are detected
                        if len(sorted_iters) > 1:
                            print(f"  [Multi-Iteration] {succ['formula']} appears at iterations: {iter_label}")
    
    # After all nodes are created, collect successor data for edge creation
    # Store ALL succ entries for edge creation (multiple edges per node)
    print(f"\n[Debug] Collecting successor edge data from {len(successors_by_iter)} iteration levels")
    for iter_level in successors_by_iter:
        for succ in successors_by_iter[iter_level]:
            if succ['smile'] in succ_smile_to_node_id:
                succ_data.append((succ_smile_to_node_id[succ['smile']], succ))
    
    print(f"[Debug] Collected {len(succ_data)} successor edges to create")
    
    # SECOND PASS: Create edges now that all nodes are in succ_smile_to_node_id
    successor_edges_created = 0
    for node_id, succ in succ_data:
        # Determine edge source based on "connected_to" field (for depth > 1)
        if 'connected_to' in succ and succ['connected_to'] != target_node:
            # This is a grandchild or deeper - connect from intermediate node
            connected_to_smile = succ['connected_to']
            
            # Look up intermediate by SMILES only (now one node per SMILES)
            if connected_to_smile in succ_smile_to_node_id:
                edge_source = succ_smile_to_node_id[connected_to_smile]
            else:
                # Intermediate not found, skip this edge
                print(f"    [Warning] Intermediate node {connected_to_smile[:30]} not found for {succ['formula']}, skipping edge")
                continue
        else:
            # Direct successor of target
            edge_source = 'target'
        
        # Get edge color based on Ea value
        edge_color = get_edge_color(succ.get('Ea'))
        
        # Format Ea value for label
        ea_value = succ.get('Ea')
        if ea_value is not None:
            try:
                edge_label = f"{float(ea_value):.2f}"
            except (ValueError, TypeError):
                edge_label = str(ea_value)
        else:
            edge_label = ''
        
        # Create edge with Ea label and color coding
        dot.edge(edge_source, node_id, label=edge_label, color=edge_color, penwidth='3.0', fontsize='12', fontcolor='black')
        successor_edges_created += 1
        print(f"    [Graph] Creating successor edge: {edge_source} -> {succ['formula']} (Node: {node_id}), Ea={ea_value}")
    
    print(f"\n[Debug] Created {successor_edges_created} successor edges in total")
    
    # Save the graph
    suffix = "_with_images" if use_images else "_text_only"
    output_file = output_path / f"hierarchical_graph{suffix}"
    
    # Create a separate edge color legend
    create_edge_legend(output_path, suffix)
    
    try:
        # Render as PNG
        dot.render(str(output_file), format='png', cleanup=True)
        print(f"Saved hierarchical graph to {output_file}.png")
        
        # Also save DOT source
        dot.save(str(output_file) + '.dot')
        print(f"Saved DOT source to {output_file}.dot")
        
        # Try to render as SVG for better quality
        try:
            dot.render(str(output_file) + '_svg', format='svg', cleanup=True)
            print(f"Saved hierarchical graph (SVG) to {output_file}_svg.svg")
        except:
            pass
            
    except Exception as e:
        print(f"Error rendering hierarchical graph: {e}")
        # Save DOT source anyway
        with open(str(output_file) + '.dot', 'w') as f:
            f.write(dot.source)
        print(f"Saved DOT source to {output_file}.dot (render with: dot -Tpng {output_file}.dot -o {output_file}.png)")
    
    # Export transparent molecule SVGs with iteration labels
    if use_images:
        # Combine all node mappings for export
        combined_smile_to_node_id = {}
        combined_smile_to_node_id.update(smile_to_node_id)  # predecessors
        combined_smile_to_node_id[target_node] = 'target'   # target
        combined_smile_to_node_id.update(succ_smile_to_node_id)  # successors
        export_transparent_molecule_svgs(combined_smile_to_node_id, G, output_path, prefix="")

def create_shared_pathways_comparison_graph(
    cl_graph_file: str,
    oh_graph_file: str,
    target_smile: str,
    output_path: Path,
    depth: int = 1,
    use_images: bool = True
):
    """
    Create a hierarchical graph visualization comparing Cl and OH radical pathways.
    
    This function visualizes the Cl graph structure with edges colored to show:
    - Green: Pathways shared between Cl and OH graphs (same reactant→product)
    - Blue: Cl-only pathways (not present in OH graph)
    
    Args:
        cl_graph_file: Path to the Cl radical reaction network GraphML file
        oh_graph_file: Path to the OH radical reaction network GraphML file
        target_smile: SMILES string of the target/root molecule
        output_path: Path to save outputs
        depth: Connection depth (1 for iteration 1 only, 2+ for deeper connections)
        use_images: If True, use molecular structure images; if False, use text-only labels
    """
    print(f"\n{'='*60}")
    print(f"Creating Shared Pathways Comparison Graph")
    print(f"Target: {target_smile[:50]}...")
    print(f"Depth: {depth}")
    print(f"{'='*60}\n")
    
    # Load both graphs
    print("Loading Cl graph...")
    G_cl = nx.read_graphml(cl_graph_file)
    print(f"  Loaded {len(G_cl.nodes())} nodes, {len(G_cl.edges())} edges")
    
    print("Loading OH graph...")
    G_oh = nx.read_graphml(oh_graph_file)
    print(f"  Loaded {len(G_oh.nodes())} nodes, {len(G_oh.edges())} edges")
    
    # Verify target exists in Cl graph
    if target_smile not in G_cl.nodes():
        print(f"Error: Target molecule not found in Cl graph")
        return None
    
    # Build set of edges in OH graph for quick lookup
    # Edge represented as (source_smile, target_smile) tuple
    oh_edges = set()
    for u, v in G_oh.edges():
        oh_edges.add((u, v))
    
    print(f"\nOH graph has {len(oh_edges)} edges for comparison")
    
    # Get target attributes from Cl graph
    target_attrs = G_cl.nodes[target_smile]
    target_formula = target_attrs.get('molFormula', 'Unknown')
    target_iteration = target_attrs.get('iteration', 'Unknown')
    
    print(f"\nTarget molecule: {target_formula} (Iteration {target_iteration})")
    
    # Ensure output directory exists
    output_path.mkdir(parents=True, exist_ok=True)
    
    # Create directory for molecule images
    img_dir = output_path / "molecule_images_comparison"
    if use_images:
        img_dir.mkdir(parents=True, exist_ok=True)
    
    # Create visualization
    graph_type = "with_images" if use_images else "text_only"
    dot = graphviz.Digraph(comment=f'Cl vs OH Pathways Comparison ({graph_type})')
    dot.attr(rankdir='TB')  # Top to Bottom layout
    dot.attr(newrank='true')  # Enable new ranking algorithm for better layout
    
    # Graph attributes - reduced spacing and enabled staggered layout
    dot.attr('graph', 
             splines='ortho',
             ranksep='0.8',         # Reduced from 1.2 for tighter vertical spacing
             nodesep='0.3',         # Reduced from 0.5 for tighter horizontal spacing
             fontsize='20',
             concentrate='false',
             sep='+0.1',            # Reduced from +0.2
             esep='+0.05',          # Reduced from +0.1
             remincross='true',     # Minimize edge crossings
             mclimit='2.0')         # Enable staggered layout for better space usage
    
    dot.attr('edge',
             labeldistance='1.5',
             labelangle='0',
             decorate='true')
    
    if use_images:
        dot.attr('node', shape='none', fontsize='14')
    else:
        dot.attr('node', shape='box', style='rounded,filled', fontsize='14')
    
    # Helper function to count carbons in a molecule
    def count_carbons(smile):
        """Count the number of carbon atoms in a SMILES string"""
        try:
            mol = Chem.MolFromSmiles(smile)
            if mol is None:
                return 0
            carbon_count = sum(1 for atom in mol.GetAtoms() if atom.GetSymbol() == 'C')
            return carbon_count
        except:
            return 0
    
    # Helper function to check if molecule should be included (4 or 5 carbons only)
    def should_include_molecule(smile):
        """Return True if molecule has 4 or 5 carbon atoms"""
        carbon_count = count_carbons(smile)
        return carbon_count in [4, 5]
    
    # Helper function to check if molecule is a radical
    def is_radical(smile):
        """Return True if molecule is a radical (has unpaired electrons)"""
        try:
            mol = Chem.MolFromSmiles(smile)
            if mol is None:
                return False
            # Count total number of radical electrons
            num_radicals = sum(atom.GetNumRadicalElectrons() for atom in mol.GetAtoms())
            return num_radicals > 0
        except:
            return False
    
    # Helper function to get edge color based on whether it's shared
    def get_shared_edge_color(source, target):
        """
        Return edge color based on whether the pathway exists in OH graph.
        - Green (#4caf50): Shared pathway (exists in both Cl and OH)
        - Blue (#2196f3): Cl-only pathway
        """
        if (source, target) in oh_edges:
            return '#4caf50'  # Green - shared
        else:
            return '#2196f3'  # Blue - Cl-only
    
    # Collect predecessors and successors from Cl graph up to specified depth
    visited = set()
    predecessors_by_iter = {}
    successors_by_iter = {}
    
    def collect_nodes_at_depth(node, current_depth, direction='both'):
        """Recursively collect connected nodes up to specified depth"""
        if current_depth > depth or node in visited:
            return
        
        visited.add(node)
        node_attrs = G_cl.nodes[node]
        node_iter = node_attrs.get('iteration', 'Unknown')
        
        if direction in ['predecessors', 'both']:
            # Get predecessors (incoming edges)
            for pred in G_cl.predecessors(node):
                # Filter: only include molecules with 4 or 5 carbons
                if not should_include_molecule(pred) and pred != target_smile:
                    continue
                
                pred_attrs = G_cl.nodes[pred]
                pred_iter = pred_attrs.get('iteration', 'Unknown')
                
                # Filter: only include iteration 1 products when depth=1
                if depth == 1 and pred_iter != 1 and pred_iter != 'Unknown':
                    continue
                
                if pred_iter not in predecessors_by_iter:
                    predecessors_by_iter[pred_iter] = []
                
                # Store predecessor info
                pred_info = {
                    'smile': pred,
                    'formula': pred_attrs.get('molFormula', 'Unknown'),
                    'iteration': pred_iter
                }
                
                if pred_info not in predecessors_by_iter[pred_iter]:
                    predecessors_by_iter[pred_iter].append(pred_info)
                
                if current_depth < depth:
                    collect_nodes_at_depth(pred, current_depth + 1, 'predecessors')
        
        if direction in ['successors', 'both']:
            # Get successors (outgoing edges)
            for succ in G_cl.successors(node):
                # Filter: only include molecules with 4 or 5 carbons
                if not should_include_molecule(succ) and succ != target_smile:
                    continue
                
                succ_attrs = G_cl.nodes[succ]
                succ_iter = succ_attrs.get('iteration', 'Unknown')
                
                # Filter: only include iteration 1 products when depth=1
                # UNLESS the parent is a radical from iteration 1, then allow iteration 2
                if depth == 1 and succ_iter != 1 and succ_iter != 'Unknown':
                    # Allow iteration 2 ONLY if current node is a RADICAL from iteration 1
                    if not (node_iter == 1 and is_radical(node) and succ_iter == 2):
                        continue
                
                if succ_iter not in successors_by_iter:
                    successors_by_iter[succ_iter] = []
                
                # Store successor info
                succ_info = {
                    'smile': succ,
                    'formula': succ_attrs.get('molFormula', 'Unknown'),
                    'iteration': succ_iter
                }
                
                if succ_info not in successors_by_iter[succ_iter]:
                    successors_by_iter[succ_iter].append(succ_info)
                
                # For iteration 1 RADICAL molecules, continue collecting their iteration 2 products
                if depth == 1 and node_iter == 1 and is_radical(node):
                    collect_nodes_at_depth(succ, current_depth + 1, 'successors')
                elif current_depth < depth:
                    collect_nodes_at_depth(succ, current_depth + 1, 'successors')
    
    # Start collection from target
    collect_nodes_at_depth(target_smile, 0, 'both')
    
    # Count total molecules after filtering
    total_pred_count = sum(len(preds) for preds in predecessors_by_iter.values())
    total_succ_count = sum(len(succs) for succs in successors_by_iter.values())
    
    print(f"\nFound {len(visited)} connected molecules in Cl graph (filtered to 4-5 carbons)")
    print(f"  Predecessors: {total_pred_count} molecules across {len(predecessors_by_iter)} iterations")
    print(f"  Successors: {total_succ_count} molecules across {len(successors_by_iter)} iterations")
    
    # Track node IDs for edge creation
    smile_to_node_id = {}
    node_counter = 0
    
    # Add target node (center)
    target_node_id = f"target_{target_smile[:20]}"
    smile_to_node_id[target_smile] = target_node_id
    
    if use_images:
        # Generate target molecule image as PNG for GraphViz compatibility
        img_filename = f"target.png"
        img_path = img_dir / img_filename
        generate_molecule_image(target_smile, img_path, img_size=(250, 250), transparent=False, format='png')
        
        # Use absolute path for GraphViz
        img_path_abs = img_path.absolute()
        
        # Create HTML label with image and text
        html_label = f'''<<TABLE BORDER="0" CELLBORDER="0" CELLSPACING="0" BGCOLOR="#fff9c4">
        <TR><TD><IMG SRC="{img_path_abs}"/></TD></TR>
        <TR><TD><FONT POINT-SIZE="16"><B>{target_formula}</B></FONT></TD></TR>
        <TR><TD><FONT POINT-SIZE="14"><B>Iter: {target_iteration}</B></FONT></TD></TR>
        </TABLE>>'''
        
        dot.node(target_node_id, label=html_label)
    else:
        dot.node(target_node_id, label=f"{target_formula}\\nIter: {target_iteration}",
                style='rounded,filled', fillcolor='#fff9c4', fontsize='14')
    
    # Add predecessor nodes organized by iteration
    pred_iterations = sorted(predecessors_by_iter.keys(), key=lambda x: (x != 'Unknown', x))
    
    for iter_level in pred_iterations:
        with dot.subgraph() as s:
            s.attr(rank='same')
            
            for pred in predecessors_by_iter[iter_level]:
                smile = pred['smile']
                
                if smile not in smile_to_node_id:
                    node_id = f"pred_{node_counter}_{smile[:20]}"
                    node_counter += 1
                    smile_to_node_id[smile] = node_id
                    
                    if use_images:
                        # Generate predecessor molecule image as PNG for GraphViz compatibility
                        img_filename = f"pred_{node_counter}.png"
                        img_path = img_dir / img_filename
                        generate_molecule_image(smile, img_path, img_size=(250, 250), transparent=False, format='png')
                        
                        # Use absolute path for GraphViz
                        img_path_abs = img_path.absolute()
                        
                        html_label = f'''<<TABLE BORDER="0" CELLBORDER="0" CELLSPACING="0" BGCOLOR="#f0f0f0">
                        <TR><TD><IMG SRC="{img_path_abs}"/></TD></TR>
                        <TR><TD><FONT POINT-SIZE="16"><B>{pred['formula']}</B></FONT></TD></TR>
                        <TR><TD><FONT POINT-SIZE="14"><B>Iter: {iter_level}</B></FONT></TD></TR>
                        </TABLE>>'''
                        
                        s.node(node_id, label=html_label)
                    else:
                        s.node(node_id, label=f"{pred['formula']}\\nIter: {iter_level}",
                              style='rounded,filled', fillcolor='#f0f0f0', fontsize='14')
    
    # Add successor nodes organized by iteration
    succ_iterations = sorted(successors_by_iter.keys(), key=lambda x: (x != 'Unknown', x))
    
    for iter_level in succ_iterations:
        with dot.subgraph() as s:
            s.attr(rank='same')
            
            for succ in successors_by_iter[iter_level]:
                smile = succ['smile']
                
                if smile not in smile_to_node_id:
                    node_id = f"succ_{node_counter}_{smile[:20]}"
                    node_counter += 1
                    smile_to_node_id[smile] = node_id
                    
                    if use_images:
                        # Generate successor molecule image as PNG for GraphViz compatibility
                        img_filename = f"succ_{node_counter}.png"
                        img_path = img_dir / img_filename
                        generate_molecule_image(smile, img_path, img_size=(250, 250), transparent=False, format='png')
                        
                        # Use absolute path for GraphViz
                        img_path_abs = img_path.absolute()
                        
                        # Create HTML label with image and text
                        html_label = f'''<<TABLE BORDER="0" CELLBORDER="0" CELLSPACING="0" BGCOLOR="#f0f0f0">
                        <TR><TD><IMG SRC="{img_path_abs}"/></TD></TR>
                        <TR><TD><FONT POINT-SIZE="16"><B>{succ['formula']}</B></FONT></TD></TR>
                        <TR><TD><FONT POINT-SIZE="14"><B>Iter: {iter_level}</B></FONT></TD></TR>
                        </TABLE>>'''
                        
                        s.node(node_id, label=html_label)
                    else:
                        s.node(node_id, label=f"{succ['formula']}\\nIter: {iter_level}",
                              style='rounded,filled', fillcolor='#f0f0f0', fontsize='14')
    
    # Add edges with color coding based on shared/Cl-only pathways
    shared_count = 0
    cl_only_count = 0
    
    # Predecessor edges (pointing TO target)
    for iter_level in predecessors_by_iter:
        for pred in predecessors_by_iter[iter_level]:
            if pred['smile'] in smile_to_node_id and target_smile in smile_to_node_id:
                source_id = smile_to_node_id[pred['smile']]
                target_id = smile_to_node_id[target_smile]
                
                # Check if this edge exists in OH graph
                edge_color = get_shared_edge_color(pred['smile'], target_smile)
                
                if edge_color == '#4caf50':
                    shared_count += 1
                else:
                    cl_only_count += 1
                
                # Get edge attributes from Cl graph
                edge_data = G_cl.get_edge_data(pred['smile'], target_smile)
                if edge_data:
                    # Debug: print available edge attributes (only for first edge)
                    if shared_count + cl_only_count == 0:
                        print(f"\nDebug - Available edge attributes: {edge_data.keys()}")
                        print(f"Debug - Full edge data: {edge_data}")
                    
                    # Get Ea value and format it
                    ea_value = edge_data.get('Ea', None)
                    if ea_value is not None:
                        try:
                            # Format as float with 2 decimal places
                            edge_label = f"{float(ea_value):.2f}"
                        except (ValueError, TypeError):
                            edge_label = str(ea_value)
                    else:
                        edge_label = ''
                else:
                    edge_label = ''
                
                dot.edge(source_id, target_id,
                        label=edge_label,
                        color=edge_color,
                        penwidth='3.0',
                        fontsize='12',
                        fontcolor='black')
    
    # Successor edges (pointing FROM target OR from iteration 1 radicals)
    for iter_level in successors_by_iter:
        for succ in successors_by_iter[iter_level]:
            if succ['smile'] not in smile_to_node_id:
                continue
            
            target_id = smile_to_node_id[succ['smile']]
            
            # Find the parent of this successor in the Cl graph
            # Check all predecessors of this successor
            found_edge = False
            for parent in G_cl.predecessors(succ['smile']):
                if parent in smile_to_node_id:
                    source_id = smile_to_node_id[parent]
                    
                    # Check if this edge exists in OH graph
                    edge_color = get_shared_edge_color(parent, succ['smile'])
                    
                    if edge_color == '#4caf50':
                        shared_count += 1
                    else:
                        cl_only_count += 1
                    
                    # Get edge attributes from Cl graph
                    edge_data = G_cl.get_edge_data(parent, succ['smile'])
                    if edge_data:
                        ea_value = edge_data.get('Ea', None)
                        if ea_value is not None:
                            try:
                                edge_label = f"{float(ea_value):.2f}"
                            except (ValueError, TypeError):
                                edge_label = str(ea_value)
                        else:
                            edge_label = ''
                    else:
                        edge_label = ''
                    
                    dot.edge(source_id, target_id,
                            label=edge_label,
                            color=edge_color,
                            penwidth='3.0',
                            fontsize='12',
                            fontcolor='black')
                    found_edge = True
                    break  # Only need one parent connection
            
            # Fallback: if no parent found in our node set, connect to target
            if not found_edge and target_smile in smile_to_node_id:
                source_id = smile_to_node_id[target_smile]
                edge_color = get_shared_edge_color(target_smile, succ['smile'])
                
                if edge_color == '#4caf50':
                    shared_count += 1
                else:
                    cl_only_count += 1
                
                # Get edge attributes from Cl graph
                edge_data = G_cl.get_edge_data(target_smile, succ['smile'])
                if edge_data:
                    ea_value = edge_data.get('Ea', None)
                    if ea_value is not None:
                        try:
                            edge_label = f"{float(ea_value):.2f}"
                        except (ValueError, TypeError):
                            edge_label = str(ea_value)
                    else:
                        edge_label = ''
                else:
                    edge_label = ''
                
                dot.edge(source_id, target_id,
                        label=edge_label,
                        color=edge_color,
                        penwidth='3.0',
                        fontsize='12',
                        fontcolor='black')
    
    print(f"\nEdge statistics:")
    print(f"  Shared pathways (Cl + OH): {shared_count} (green)")
    print(f"  Cl-only pathways: {cl_only_count} (blue)")
    print(f"  Total: {shared_count + cl_only_count}")
    
    # Create CSV file with pathway information
    pathway_data = []
    
    # Add target molecule
    pathway_data.append({
        'SMILES': target_smile,
        'Formula': target_formula,
        'Iteration': target_iteration,
        'Type': 'Target',
        'Pathway_Type': 'N/A'
    })
    
    # Add predecessors
    for iter_level in predecessors_by_iter:
        for pred in predecessors_by_iter[iter_level]:
            # Check if this edge is shared or Cl-only
            edge_color = get_shared_edge_color(pred['smile'], target_smile)
            pathway_type = 'Shared (Cl + OH)' if edge_color == '#4caf50' else 'Cl-only'
            
            pathway_data.append({
                'SMILES': pred['smile'],
                'Formula': pred['formula'],
                'Iteration': pred['iteration'],
                'Type': 'Predecessor',
                'Pathway_Type': pathway_type
            })
    
    # Add successors
    for iter_level in successors_by_iter:
        for succ in successors_by_iter[iter_level]:
            # Find parent to determine pathway type
            pathway_type = 'N/A'
            for parent in G_cl.predecessors(succ['smile']):
                if parent in smile_to_node_id:
                    edge_color = get_shared_edge_color(parent, succ['smile'])
                    pathway_type = 'Shared (Cl + OH)' if edge_color == '#4caf50' else 'Cl-only'
                    break
            
            pathway_data.append({
                'SMILES': succ['smile'],
                'Formula': succ['formula'],
                'Iteration': succ['iteration'],
                'Type': 'Successor',
                'Pathway_Type': pathway_type
            })
    
    # Save to CSV
    csv_file = output_path / f"shared_pathways_data_depth{depth}.csv"
    pathway_df = pd.DataFrame(pathway_data)
    pathway_df.to_csv(csv_file, index=False)
    print(f"\nSaved pathway data to {csv_file}")
    print(f"  Total molecules: {len(pathway_data)}")
    print(f"  Predecessors: {len([p for p in pathway_data if p['Type'] == 'Predecessor'])}")
    print(f"  Successors: {len([p for p in pathway_data if p['Type'] == 'Successor'])}")
    
    # Render the graph
    suffix = "_with_images" if use_images else "_text_only"
    output_file = output_path / f"shared_pathways_comparison_depth{depth}{suffix}"
    
    try:
        dot.render(str(output_file), format='png', cleanup=True)
        print(f"\nSaved comparison graph to {output_file}.png")
        
        # Also save as PDF for better quality
        try:
            dot.render(str(output_file), format='pdf', cleanup=False)
            print(f"Saved PDF version to {output_file}.pdf")
        except:
            pass
    except Exception as e:
        print(f"Error rendering comparison graph: {e}")
        with open(str(output_file) + '.dot', 'w') as f:
            f.write(dot.source)
        print(f"Saved DOT source to {output_file}.dot")
    
    # Export transparent molecule SVGs with iteration labels
    if use_images:
        # Combine all node mappings for export
        combined_smile_to_node_id = {}
        combined_smile_to_node_id.update(smile_to_node_id)  # all molecules (pred, target, succ)
        export_transparent_molecule_svgs(combined_smile_to_node_id, G_cl, output_path, prefix="comparison_")
    
    # Create legend for the comparison
    create_comparison_legend(output_path, suffix)
    
    return {
        'shared_count': shared_count,
        'cl_only_count': cl_only_count,
        'total_edges': shared_count + cl_only_count
    }


def create_comparison_legend(output_path: Path, suffix: str = ""):
    """
    Create a matplotlib-based legend for the Cl/OH pathway comparison.
    
    Args:
        output_path: Directory to save the legend image
        suffix: Suffix for the filename
    """
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    import matplotlib.patches as mpatches
    
    fig, ax = plt.subplots(figsize=(6, 2))
    ax.axis('off')
    
    # Define color patches for the legend
    green_patch = mpatches.Patch(color='#4caf50', label='Shared pathways (Cl + OH)')
    blue_patch = mpatches.Patch(color='#2196f3', label='Cl-only pathways')
    
    # Create legend
    legend = ax.legend(handles=[green_patch, blue_patch],
                      loc='center',
                      fontsize=14,
                      title='Pathway Comparison',
                      title_fontsize=16,
                      frameon=True,
                      fancybox=True,
                      shadow=True)
    
    # Save the legend
    legend_file = output_path / f"comparison_legend{suffix}.png"
    plt.savefig(str(legend_file), bbox_inches='tight', dpi=200, facecolor='white')
    plt.close()
    
    print(f"Saved comparison legend to {legend_file}")


def find_connected_molecules(graph_file: str, target_smile: str = None, 
                            target_formula: str = None, target_rank: int = None,
                            metric: str = None, depth: int = 1, 
                            output_dir: str = None) -> Dict:
    """
    Find connected molecules for a target molecule in the reaction network.
    
    ENHANCEMENTS (depth > 1):
    - Finds ALL instances of target molecule at different iterations
    - Includes ALL pathways to target (alternative routes through different intermediates)
    - Captures both direct pathways (e.g., Iter1→Target) and indirect ones (e.g., Iter1→Iter2→Target)
    - Ensures root→Iter1 connections are shown for ALL Iter1 nodes in pathway tree
    - Shows complete reaction landscape from roots through all intermediates to target
    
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
            
            # Debug: Print Ea values to verify they're different
            ea_value = edge_attrs.get('Ea', 'Unknown')
            delta_e_value = edge_attrs.get('deltaE', 'Unknown')
            reaction_type = edge_attrs.get('reaction_type', 'Unknown')
            print(f"  Predecessor: {pred_attrs.get('molFormula', 'Unknown')} ({pred[:30]}...) -> Target")
            print(f"    Ea = {ea_value}, ΔE = {delta_e_value}, Type = {reaction_type}")
            
            result["connections"]["predecessors"].append({
                "smile": pred,
                "formula": pred_attrs.get('molFormula', 'Unknown'),
                "iteration": pred_attrs.get('iteration', 'Unknown'),
                "all_iterations": pred_attrs.get('all_iterations', str(pred_attrs.get('iteration', 'Unknown'))),
                # "deltaE": pred_attrs.get('deltaE', 'Unknown'),
                "relationship": edge_attrs.get('reaction_type', 'Unknown'),
                "edge_attributes": edge_attrs,
                "node_attributes": pred_attrs,
                "Ea": ea_value,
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
                "all_iterations": succ_attrs.get('all_iterations', str(succ_attrs.get('iteration', 'Unknown'))),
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
        
        # Track Molecule objects by SMILES for proper parent-child relationships
        smile_to_molecule = {}
        smile_to_pathway = {}
        
        # Create target molecule and pathway
        smile_to_molecule[target_node] = targetMol
        targetPathway = MoleculePathway(molecule=targetMol, iteration=target_attrs.get('iteration', None))
        targetPathway.molFormula = target_attrs.get('molFormula', 'Unknown')
        smile_to_pathway[target_node] = targetPathway
        
        # Get predecessors by depth
        # Use (smile, parent) tuples to track edges, not just nodes
        # This allows same molecule to appear multiple times with different parents
        visited_edges = set()
        current_nodes = {target_node}
        for d in range(1, depth + 1):
            next_nodes = set()
            for node in current_nodes:
                for pred in G.predecessors(node):
                    # Create edge identifier
                    edge_id = (pred, node)
                    if edge_id not in visited_edges:
                        if d not in predecessors_by_depth:
                            predecessors_by_depth[d] = []
                        
                        pred_attrs = G.nodes[pred]
                        edge_attrs = G.edges[pred, node] if (pred, node) in G.edges else {}
                        
                        predecessors_by_depth[d].append({
                            "smile": pred,
                            "formula": pred_attrs.get('molFormula', 'Unknown'),
                            "iteration": pred_attrs.get('iteration', 'Unknown'),
                            "all_iterations": pred_attrs.get('all_iterations', str(pred_attrs.get('iteration', 'Unknown'))),
                            "deltaE": edge_attrs.get('deltaE', 'Unknown'),
                            "relationship": edge_attrs.get('reaction_type', 'Unknown'),
                            "edge_attributes": edge_attrs,
                            "node_attributes": pred_attrs,
                            "connected_to": node,
                            "Ea": edge_attrs.get('Ea', 'Unknown')
                        })
                        
                        # Create molecule with edge attributes (Ea/deltaE from reaction)
                        predMol = Molecule(molecule=Chem.MolFromSmiles(pred),
                                          Ea=edge_attrs.get('Ea', None),
                                          deltaE=edge_attrs.get('deltaE', None))
                        predPathway = MoleculePathway(molecule=predMol, iteration=pred_attrs.get('iteration', None))
                        predPathway.molFormula = pred_attrs.get('molFormula', 'Unknown')
                        
                        # Store molecule and pathway
                        smile_to_molecule[pred] = predMol
                        smile_to_pathway[pred] = predPathway
                        
                        # Connect to the INTERMEDIATE node (not target)
                        if node in smile_to_molecule:
                            intermediate_mol = smile_to_molecule[node]
                            intermediate_mol.appendParent(predMol)
                            
                            # Create a pathway for the intermediate with this predecessor as parent
                            if node in smile_to_pathway:
                                intermediate_pathway = smile_to_pathway[node]
                                # Only set optimal parent if not already set
                                if not hasattr(intermediate_pathway, 'optimal_parent') or intermediate_pathway.optimal_parent is None:
                                    intermediate_pathway.optimal_parent = predPathway
                        
                        molecule_pathway.append(predPathway)
                                                
                        next_nodes.add(pred)
                        visited_edges.add(edge_id)
            
            current_nodes = next_nodes
        
        # Get successors by depth
        # Use (parent, smile) tuples to track edges, not just nodes
        visited_succ_edges = set()
        current_nodes = {target_node}
        for d in range(1, depth + 1):
            next_nodes = set()
            for node in current_nodes:
                for succ in G.successors(node):
                    # Create edge identifier
                    edge_id = (node, succ)
                    if edge_id not in visited_succ_edges:
                        if d not in successors_by_depth:
                            successors_by_depth[d] = []
                        
                        succ_attrs = G.nodes[succ]
                        edge_attrs = G.edges[node, succ] if (node, succ) in G.edges else {}
                        
                        successors_by_depth[d].append({
                            "smile": succ,
                            "formula": succ_attrs.get('molFormula', 'Unknown'),
                            "iteration": succ_attrs.get('iteration', 'Unknown'),
                            "all_iterations": succ_attrs.get('all_iterations', str(succ_attrs.get('iteration', 'Unknown'))),
                            "deltaE": edge_attrs.get('deltaE', 'Unknown'),
                            "relationship": edge_attrs.get('reaction_type', 'Unknown'),
                            "edge_attributes": edge_attrs,
                            "node_attributes": succ_attrs,
                            "connected_to": node,
                            "Ea": edge_attrs.get('Ea', 'Unknown')
                        })
                        
                        # Create molecule with edge attributes (Ea/deltaE from reaction)
                        succMol = Molecule(molecule=Chem.MolFromSmiles(succ),
                                          Ea=edge_attrs.get('Ea', None),
                                          deltaE=edge_attrs.get('deltaE', None))
                        succPathway = MoleculePathway(molecule=succMol, iteration=succ_attrs.get('iteration', None))
                        succPathway.molFormula = succ_attrs.get('molFormula', 'Unknown')
                        
                        # Store molecule and pathway
                        smile_to_molecule[succ] = succMol
                        smile_to_pathway[succ] = succPathway
                        
                        # Connect to the INTERMEDIATE node (not target)
                        if node in smile_to_molecule:
                            intermediate_mol = smile_to_molecule[node]
                            succMol.appendParent(intermediate_mol)
                            
                            # Set the intermediate as optimal parent
                            if node in smile_to_pathway:
                                intermediate_pathway = smile_to_pathway[node]
                                succPathway.optimal_parent = intermediate_pathway
                        
                        molecule_pathway.append(succPathway)

                        next_nodes.add(succ)
                        visited_succ_edges.add(edge_id)
            
            current_nodes = next_nodes
        
        # Add target pathway to molecule_pathway list
        molecule_pathway.append(targetPathway)
        
        # ENHANCEMENT 1: Find ALL instances of target molecule at different iterations
        # and include their predecessors as alternative pathways
        target_formula = result['target']['formula']
        all_target_instances = [node for node, attrs in G.nodes(data=True) 
                               if attrs.get('molFormula') == target_formula and node != target_node]
        
        if all_target_instances:
            print(f"\nFound {len(all_target_instances)} additional instance(s) of target molecule at different iterations")
            for alt_target in all_target_instances:
                alt_attrs = G.nodes[alt_target]
                alt_iteration = alt_attrs.get('iteration', 'Unknown')
                print(f"  Alternative target at iteration {alt_iteration}")
                
                # BFS to get ALL predecessors of this alternative target (full pathway)
                alt_visited_edges = set()
                alt_current = {alt_target}
                
                for alt_depth in range(1, depth + 1):
                    alt_next = set()
                    for node in alt_current:
                        for pred in G.predecessors(node):
                            alt_edge_id = (pred, node)
                            if alt_edge_id not in visited_edges and alt_edge_id not in alt_visited_edges:
                                pred_attrs = G.nodes[pred]
                                edge_attrs = G.edges[pred, node]
                                
                                # Determine depth based on predecessor iteration
                                pred_iter = pred_attrs.get('iteration', 0)
                                try:
                                    pred_depth = int(pred_iter) + 1 if pred_iter != 'Unknown' else alt_depth
                                except:
                                    pred_depth = alt_depth
                                
                                if pred_depth not in predecessors_by_depth:
                                    predecessors_by_depth[pred_depth] = []
                                
                                predecessors_by_depth[pred_depth].append({
                                    "smile": pred,
                                    "formula": pred_attrs.get('molFormula', 'Unknown'),
                                    "iteration": pred_attrs.get('iteration', 'Unknown'),
                                    "all_iterations": pred_attrs.get('all_iterations', str(pred_attrs.get('iteration', 'Unknown'))),
                                    "deltaE": edge_attrs.get('deltaE', 'Unknown'),
                                    "relationship": edge_attrs.get('reaction_type', 'Unknown'),
                                    "edge_attributes": edge_attrs,
                                    "node_attributes": pred_attrs,
                                    "connected_to": node,
                                    "Ea": edge_attrs.get('Ea', 'Unknown'),
                                    "leads_to_iteration": alt_iteration  # Mark which target iteration this leads to
                                })
                                
                                # Create molecule and pathway
                                predMol = Molecule(molecule=Chem.MolFromSmiles(pred),
                                                  Ea=edge_attrs.get('Ea', None),
                                                  deltaE=edge_attrs.get('deltaE', None))
                                predPathway = MoleculePathway(molecule=predMol, iteration=pred_attrs.get('iteration', None))
                                predPathway.molFormula = pred_attrs.get('molFormula', 'Unknown')
                                
                                # Store molecule and pathway
                                if pred not in smile_to_molecule:
                                    smile_to_molecule[pred] = predMol
                                    smile_to_pathway[pred] = predPathway
                                    
                                    # Connect to intermediate
                                    if node in smile_to_molecule:
                                        intermediate_mol = smile_to_molecule[node]
                                        predMol.appendParent(intermediate_mol)
                                        
                                        if node in smile_to_pathway:
                                            intermediate_pathway = smile_to_pathway[node]
                                            if not hasattr(predPathway, 'optimal_parent') or predPathway.optimal_parent is None:
                                                predPathway.optimal_parent = intermediate_pathway
                                    
                                    molecule_pathway.append(predPathway)
                                
                                visited_edges.add(alt_edge_id)
                                alt_visited_edges.add(alt_edge_id)
                                alt_next.add(pred)
                    
                    alt_current = alt_next
        
        # ENHANCEMENT: Add root→Iter1 connections for all Iter1 nodes in pathway
        # Collect all Iteration 1 nodes that are in the pathway tree
        iter1_nodes_in_pathway = set()
        for depth_level, preds in predecessors_by_depth.items():
            for pred in preds:
                pred_iter = pred.get('iteration')
                if pred_iter == 1 or pred_iter == '1':
                    iter1_nodes_in_pathway.add(pred['smile'])
        
        print(f"\nFound {len(iter1_nodes_in_pathway)} Iteration 1 node(s) in pathway to target")
        
        # For each Iter1 node, ensure its root connections are included
        root_to_iter1_added = 0
        for iter1_smile in iter1_nodes_in_pathway:
            # Get all predecessors of this Iter1 node (should be roots at Iter0)
            for root_smile in G.predecessors(iter1_smile):
                root_attrs = G.nodes[root_smile]
                root_iter = root_attrs.get('iteration')
                
                # Check if this is a root node (Iter0) and edge not already added
                root_iter1_edge = (root_smile, iter1_smile)
                if (root_iter == 0 or root_iter == '0') and root_iter1_edge not in visited_edges:
                    edge_attrs = G.edges[root_smile, iter1_smile]
                    
                    # Determine appropriate depth for this root
                    # Root should be at depth based on its iteration
                    root_depth = 1  # Roots are typically one level above Iter1
                    
                    if root_depth not in predecessors_by_depth:
                        predecessors_by_depth[root_depth] = []
                    
                    predecessors_by_depth[root_depth].append({
                        "smile": root_smile,
                        "formula": root_attrs.get('molFormula', 'Unknown'),
                        "iteration": root_attrs.get('iteration', 'Unknown'),
                        "all_iterations": root_attrs.get('all_iterations', str(root_attrs.get('iteration', 'Unknown'))),
                        "deltaE": edge_attrs.get('deltaE', 'Unknown'),
                        "relationship": edge_attrs.get('reaction_type', 'Unknown'),
                        "edge_attributes": edge_attrs,
                        "node_attributes": root_attrs,
                        "connected_to": iter1_smile,
                        "Ea": edge_attrs.get('Ea', 'Unknown')
                    })
                    
                    # Create molecule and pathway for root
                    rootMol = Molecule(molecule=Chem.MolFromSmiles(root_smile),
                                      Ea=edge_attrs.get('Ea', None),
                                      deltaE=edge_attrs.get('deltaE', None))
                    rootPathway = MoleculePathway(molecule=rootMol, iteration=root_attrs.get('iteration', None))
                    rootPathway.molFormula = root_attrs.get('molFormula', 'Unknown')
                    
                    # Store molecule and pathway
                    if root_smile not in smile_to_molecule:
                        smile_to_molecule[root_smile] = rootMol
                        smile_to_pathway[root_smile] = rootPathway
                        molecule_pathway.append(rootPathway)
                    
                    # Connect root to Iter1 node
                    if iter1_smile in smile_to_molecule:
                        iter1_mol = smile_to_molecule[iter1_smile]
                        iter1_mol.appendParent(rootMol)
                        
                        if iter1_smile in smile_to_pathway:
                            iter1_pathway = smile_to_pathway[iter1_smile]
                            # Set root as parent if not already set
                            if not hasattr(iter1_pathway, 'optimal_parent') or iter1_pathway.optimal_parent is None:
                                iter1_pathway.optimal_parent = rootPathway
                    
                    visited_edges.add(root_iter1_edge)
                    root_to_iter1_added += 1
        
        if root_to_iter1_added > 0:
            print(f"Added {root_to_iter1_added} root→Iter1 connection(s)")
        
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

        # ===== rNetgraph creation (COMMENTED OUT - using hierarchical graph instead) =====
        # graphPath= output_path / "rNetgraph"
        # graphPath.mkdir(parents=True, exist_ok=True)

        # assets_dir = graphPath / "assets"
        # assets_dir.mkdir(exist_ok=True)
        # compounds_file = assets_dir / "compounds.csv"
        # reactions_file = assets_dir / "reactions.csv"

        # create_compounds_csv(molecule_pathway, output_file=str(assets_dir/ "compounds.csv"), key='Struct')
        # create_reactions_csv(molecule_pathway, output_file=str(assets_dir/ "reactions.csv"), key='Struct')
        # # try:
        # #     visualize(str(assets_dir/ "compounds.csv"), str(assets_dir/ "reactions.csv"), keywords='MolStruct', output_prefix=str(graphPath / "Graph"))
        # # except Exception as e:
        # #     print(f"Error creating visualizations: {e}")

        # try:
        # # Create a network from the CSV files
        #     network = parser.parse_network_from_file(
        #     compounds_file,
        #     reactions_file
        #     )
        #     print(f"Successfully parsed network with {len(network.compounds)} compounds "
        #           f"and {len(network.reactions)} reactions")
        # except Exception as e:
        #     print(f"Error creating network: {str(e)}", file=sys.stderr) 
        #     raise
        
        # colorbar_cfg = ColorbarCfg(width=2)
        # chem_cfg = ChemCfg(e_units='kcal/mol')
        # node_cfg=NodeCfg(opts={'size':'50','labelloc':'b','fontsize':'20'})
        # edge_cfg=EdgeCfg(width=3,opts={'fontsize':'30'})
        # graph_cfg = GraphCfg(colorscheme=PLASMA,opts={'size':'100','ratio':'0.4','newrank':'true','pack':'true'},
        #                      edge=edge_cfg,node=node_cfg)
        
        # graph=plotter.thermo.build_dotgraph(network,colorbar_cfg=colorbar_cfg,
        #                                     chem_cfg=chem_cfg,graph_cfg=graph_cfg)
        
        # # Use os.path.join to create paths properly
        # dot_file = graphPath / f"{mol_formula}.dot"
        # with open(dot_file, 'w', encoding="utf8") as of:
        #     of.write(str(graph))

        # # Generating a PNG from the created .dot file
        # png_file = graphPath / f"{mol_formula}.png"
        # subprocess.run(f'dot -Tpng {dot_file} -o {png_file}', shell=True)
        # ===== END rNetgraph creation =====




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
        
        # Create hierarchical graph visualizations (both with images and text-only)
        try:
            print("\nCreating hierarchical graph with molecular structure images...")
            create_hierarchical_graph(G, target_node, result, output_path, depth, use_images=True)
        except Exception as e:
            print(f"Error creating hierarchical graph with images: {e}")
        
        try:
            print("\nCreating text-only hierarchical graph...")
            create_hierarchical_graph(G, target_node, result, output_path, depth, use_images=False)
        except Exception as e:
            print(f"Error creating text-only hierarchical graph: {e}")
    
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

baseDir="/Users/paras/Desktop/Atmospheric Project/Repository/Analysis/CCSD(t)/connected_mol"
compare_dir="/Users/paras/Desktop/Atmospheric Project/Repository/Analysis/CCSD(t)/"
output_dir = os.path.join(baseDir, "molecule_analysis/specific_molecule/Acids_np")
# 1. Analyze a specific molecule by SMILES string
graph_Cl_nP="/Users/paras/Desktop/Atmospheric Project/Repository/Analysis/iso-n-pentane/Cl-graph/Results/n-Pentane_extracted_20260129_142631/reaction_network_n-Pentane_extracted.graphml"
graph_Cl_iP="/Users/paras/Desktop/Atmospheric Project/Repository/Analysis/iso-n-pentane/Cl-graph/Results/isopentane_extracted_20260129_142631/reaction_network_isopentane_extracted.graphml"
graph_OH_np="/Users/paras/Desktop/Atmospheric Project/Repository/Analysis/iso-n-pentane/OH-graph/Results/n-Pentane_extracted_20260130_144326/reaction_network_n-Pentane_extracted.graphml"
graph_OH_ip="/Users/paras/Desktop/Atmospheric Project/Repository/Analysis/iso-n-pentane/OH-graph/Results/isopentane_extracted_20260130_144326/reaction_network_isopentane_extracted.graphml"
graph_Cl_comb="/Users/paras/Desktop/Atmospheric Project/Repository/Analysis/CCSD(t)/Cl-graph/Results/combined_1/reaction_network_combined.graphml"
graph_OH_comb="/Users/paras/Desktop/Atmospheric Project/Repository/Analysis/CCSD(t)/OH-graph/Results/combined_1/reaction_network_combined.graphml"
find_connected_molecules(
    # graph_file="/Users/paras/Desktop/Atmospheric Project/Repository/Analysis/iso-n-pentane/OH-graph/Results/combined_20251109_145700/reaction_network_combined.graphml",
    graph_file=graph_Cl_comb,
    # target_smile="[H]OC(=O)C([H])([H])[H]",
    # target_smile="[H]OC([H])([H])C([H])([H])C([H])([H])C([H])=O", #c4h802
    # target_smile="[H]OC([H])([H])C([H])(C([H])([H])[H])C([H])([H])C([H])=O",
    
    # target_smile="[H]C(=O)C([H])([H])C(=O)C([H])([H])[H]", #np_btw_3
    # target_smile="[H]C([H])([H])C(=O)C([H])([H])C([H])([H])C([H])([H])[H]",
    
    # target_smile="[H]C(=O)C(=O)C([H])([H])[H]",# np_btw_1
    # target_smile="[H]C(=O)C([H])([H])C(=O)C([H])([H])[H]",
    # target_formula="CO2",  # Example: C2H4O2 (acetic acid)
    target_smile="[H]OC(=O)C([H])([H])[H]",
    depth=2,
    output_dir=baseDir
)
# create_shared_pathways_comparison_graph(
#     cl_graph_file=graph_Cl_nP,
#     oh_graph_file=graph_OH_np,
#     target_smile="[H]C([H])([H])C(=O)C([H])([H])C([H])([H])C([H])([H])[H]",
#     output_path=Path(compare_dir) / "pathway_comparison/N-P-common",
#     depth=2,
#     use_images=True
# )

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
# 5. Compare Cl vs OH pathways for a specific molecule (NEW!)
# This shows which pathways are shared between Cl and OH radical reactions
# comparison_output_dir = Path(baseDir) / "pathway_comparison"
# comparison_output_dir.mkdir(exist_ok=True)

# create_shared_pathways_comparison_graph(
#     cl_graph_file="/Users/paras/Desktop/Atmospheric Project/Repository/Analysis/iso-n-pentane/Cl-graph/Results/combined_20251109_145354/reaction_network_combined.graphml",
#     oh_graph_file="/Users/paras/Desktop/Atmospheric Project/Repository/Analysis/iso-n-pentane/OH-graph/Results/combined_20251109_145700/reaction_network_combined.graphml",
#     target_smile="[H]OC([H])([H])C([H])([H])C([H])([H])C([H])=O",  # Same root molecule for both
#     output_path=comparison_output_dir,
#     depth=1,  # Start with depth=1 to see iteration 1 products only
#     use_images=True
# )
# 
# # Try with depth=2 to see how complex it gets:
# # create_shared_pathways_comparison_graph(
# #     cl_graph_file="/path/to/cl_graph.graphml",
# #     oh_graph_file="/path/to/oh_graph.graphml",
# #     target_smile="your_target_smile_here",
# #     output_path=comparison_output_dir,
# #     depth=2,  # Shows iteration 1 and 2 products
# #     use_images=True
# # )
