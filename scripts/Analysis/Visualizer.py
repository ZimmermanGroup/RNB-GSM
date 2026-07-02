import PIL
from rdkit import Chem
import pickle
import networkx as nx
from rdkit.Chem import rdMolDescriptors, Draw, AllChem
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from PIL import Image
Image.MAX_IMAGE_PIXELS = None  # Disable DecompressionBombError for large images
from io import BytesIO
# from pyvis.network import Network
# from IPython.display import display, HTML
import os 
import matplotlib.patches as mpatches
from networkx import nx_pydot

from matplotlib.offsetbox import OffsetImage, AnnotationBbox
from networkx.drawing.nx_agraph import graphviz_layout
from networkx.drawing.nx_pydot import pydot_layout
import random
from atmospheric_reactions.MoleculeClass import Molecule


def get_molecular_formula(mol):
        return rdMolDescriptors.CalcMolFormula(mol)


def _is_radical_mol(rdkit_mol):
    return any(atom.GetNumRadicalElectrons() > 0 for atom in rdkit_mol.GetAtoms())


def _compute_node_size_from_image(img, zoom, scale_factor=2.0, min_size=40000):
    """Estimate a circular node area (points^2) large enough for the overlaid image."""
    if img is None:
        return min_size
    width, height = img.size
    diameter_px = max(width, height) * zoom * scale_factor
    return max(min_size, diameter_px ** 2)


def _spread_nodes_horizontally(pos, nodes, min_spacing=35, image_widths_px=None, width_scale=0.55):
    """Keep original Graphviz layout and only separate adjacent nodes that are too close."""
    if not nodes:
        return

    nodes_sorted = sorted(nodes, key=lambda n: pos[n][0])
    original_x = [pos[n][0] for n in nodes_sorted]
    y_vals = [pos[n][1] for n in nodes_sorted]
    adjusted_x = list(original_x)

    # Estimate conversion from image pixels to graph x-units using current layer spread.
    if len(original_x) > 1:
        current_gaps = [original_x[i] - original_x[i - 1] for i in range(1, len(original_x))]
        positive_gaps = [g for g in current_gaps if g > 0]
    else:
        positive_gaps = []

    widths_sorted = None
    if image_widths_px is not None and len(image_widths_px) == len(nodes):
        widths_by_node = {node: width for node, width in zip(nodes, image_widths_px)}
        widths_sorted = [widths_by_node[node] for node in nodes_sorted]

    if positive_gaps and widths_sorted:
        valid_widths = [w for w in widths_sorted if w and w > 0]
        if valid_widths:
            units_per_px = (sum(positive_gaps) / len(positive_gaps)) / (sum(valid_widths) / len(valid_widths))
        else:
            units_per_px = 1.0
    else:
        units_per_px = 1.0

    # Resolve only local overlaps (too-close neighbors), preserving wider natural gaps.
    if len(adjusted_x) > 1:
        for i in range(1, len(adjusted_x)):
            required_gap = min_spacing
            if widths_sorted:
                w_left = widths_sorted[i - 1] if widths_sorted[i - 1] else 0
                w_right = widths_sorted[i] if widths_sorted[i] else 0
                required_gap_from_img = 0.5 * (w_left + w_right) * width_scale * units_per_px
                required_gap = max(required_gap, required_gap_from_img)

            current_gap = adjusted_x[i] - adjusted_x[i - 1]
            if current_gap < required_gap:
                adjusted_x[i] = adjusted_x[i - 1] + required_gap

    # Re-center modified layer to keep global placement close to Graphviz output.
    original_center = sum(original_x) / len(original_x)
    adjusted_center = sum(adjusted_x) / len(adjusted_x)
    shift = original_center - adjusted_center

    for node, x_val, y_val in zip(nodes_sorted, adjusted_x, y_vals):
        pos[node] = (x_val + shift, y_val)


def _save_figure_optimized(fig, output_path, max_width_px=5200, max_height_px=3600, min_dpi=80, max_dpi=90):
    """Save figure with bounded pixel size and PNG compression to keep file size manageable."""
    fig_w, fig_h = fig.get_size_inches()
    dpi_from_width = max_width_px / fig_w if fig_w > 0 else max_dpi
    dpi_from_height = max_height_px / fig_h if fig_h > 0 else max_dpi
    dpi = int(max(min_dpi, min(max_dpi, dpi_from_width, dpi_from_height)))

    fig.savefig(
        output_path,
        dpi=dpi,
        bbox_inches='tight',
        pad_inches=0.05,
        pil_kwargs={"optimize": True, "compress_level": 9}
    )


def _draw_edge_labels_midpoint(ax, pos, edges, edge_labels, edge_color, font_size=50, font_weight='bold'):
    """Draw edge labels at the midpoint of each edge using the same edge color."""
    for source, target in edges:
        if (source, target) not in edge_labels:
            continue
        if source not in pos or target not in pos:
            continue

        x1, y1 = pos[source]
        x2, y2 = pos[target]
        mid_x = (x1 + x2) / 2
        mid_y = (y1 + y2) / 2

        dx = x2 - x1
        dy = y2 - y1
        length = (dx ** 2 + dy ** 2) ** 0.5
        if length > 0:
            offset = min(8.0, max(3.0, length * 0.03))
            perp_x = -dy / length
            perp_y = dx / length
            mid_x += perp_x * offset
            mid_y += perp_y * offset

        ax.text(
            mid_x,
            mid_y,
            edge_labels[(source, target)],
            fontsize=font_size,
            fontweight=font_weight,
            color=edge_color,
            ha='center',
            va='center',
            bbox=dict(facecolor='white', edgecolor='none', alpha=0.8, pad=0.2),
            zorder=8,
        )

def molToImage(molecule):
    """
    Create an image of a molecule using RDKit with publication-quality rendering.
    Background color is light yellow for radicals, white for non-radicals.

    Args:
        molecule: Molecule object with .molecule (RDKit mol) and .deltaE attributes.

    Returns:
        Image: PIL Image object.
    """
    # Check if molecule has radicals
    isRadical = _is_radical_mol(molecule.molecule)
    
    # Get RDKit molecule
    mol = molecule.molecule

    def _replace_white_with_alpha(pil_img, threshold=245):
        """Convert near-white pixels to transparent for clean overlays in graph plots."""
        pil_img = pil_img.convert("RGBA")
        datas = pil_img.getdata()
        new_data = []
        for r, g, b, a in datas:
            if r >= threshold and g >= threshold and b >= threshold:
                new_data.append((r, g, b, 0))
            else:
                new_data.append((r, g, b, a))
        pil_img.putdata(new_data)
        return pil_img
    
    try:
        # Use RDKit for rendering with high quality settings
        # Generate 2D coordinates if not present
        if mol.GetNumConformers() == 0:
            AllChem.Compute2DCoords(mol)
        
        # Create drawer with high resolution
        drawer = Draw.rdMolDraw2D.MolDraw2DCairo(300, 300)
        
        # Configure drawing options for publication quality
        draw_options = drawer.drawOptions()
        draw_options.addAtomIndices = False
        draw_options.addBondIndices = False
        draw_options.bondLineWidth = 4
        draw_options.minFontSize = 35
        draw_options.maxFontSize = 35
        draw_options.annotationFontScale = 0.8
        # Keep canvas transparent instead of auto-filling white
        draw_options.clearBackground = False
        
        # Draw molecule
        drawer.DrawMolecule(mol)
        drawer.FinishDrawing()
        
        # Get PNG data
        png_bytes = drawer.GetDrawingText()
        
        # Convert to PIL Image
        img = Image.open(BytesIO(png_bytes)).convert("RGBA")
        img = _replace_white_with_alpha(img)
        
        # Apply background color based on radical status
        # if isRadical:
        #     # Add light-yellow tint only where molecule pixels exist, keep true transparency elsewhere
        #     datas = img.getdata()
        #     tinted = []
        #     for r, g, b, a in datas:
        #         if a > 0:
        #             tinted.append((255, 255, 230, 255))
        #         else:
        #             tinted.append((r, g, b, 0))
        #     img.putdata(tinted)
        
        return img
        
    except Exception as e:
        print(f"  ⚠️  Error creating image with RDKit: {e}, using fallback")
        # Fallback to simple RDKit rendering
        img = Draw.MolToImage(mol, size=(800, 800))
        
        # Convert to RGBA and remove white background
        img = _replace_white_with_alpha(img.convert("RGBA"))
        
        if isRadical:
            # Tint only drawn pixels; keep transparent background
            datas = img.getdata()
            new_data = []
            for r, g, b, a in datas:
                if a > 0:
                    new_data.append((255, 255, 230, 255))
                else:
                    new_data.append((r, g, b, 0))

            img.putdata(new_data)
            
        return img



class Products():
    def __init__(self,parent1,parent2=None,product1st=None,product2nd=None,product3rd=None,product4th=None):
        """
        Initialize the Products class with molecule and product information for multiple iterations.
        """
        self.parent=parent1
        self.product1stIter=product1st
        self.product2ndIter=product2nd
        self.product3rdIter=product3rd
        self.product4thIter=product4th
        self.uniqProd1stIter=self.findUniqueProducts(product1st)
        self.uniqProd2ndIter=self.findUniqueProducts(product2nd)    
        self.uniqProd3rdIter=self.findUniqueProducts(product3rd)
        self.uniqueGraph=self.makeUniqGraph()


    def searchProduct(self,mol):
        canonical_mol = Chem.MolToSmiles(mol.molecule, canonical=True)
        for prod in self.Allproducts3rdIter:
            lineage=prod.parents
            for ancestor in lineage:
                canonical_ances=Chem.MolToSmiles(ancestor.molecule, canonical=True)
                if canonical_ances==canonical_mol:
                    print("product exists, returning succesors")
                    index=lineage.index(ancestor)
                    return lineage[index:]
                    break
        print("no match for product found in records")
                                 
    def getLineage(self, mol):
        return mol.parents  
    
    def makeUniqGraph(self):
        G_MO=nx.DiGraph()
        molP=self.parent.molecule
        image=molToImage(self.parent)
        G_MO.add_node(self.parent, **{'mol':molP, 'formula':get_molecular_formula(molP),'image':image,'level':0,'deltaE':self.parent.deltaE,'canSmile':Chem.MolToSmiles(molP, canonical=True), 'isRadical': _is_radical_mol(molP)})
        # G_Img.add_node(image, **{'mol':molP, 'formula':get_molecular_formula(molP)})
        for product1 in self.uniqProd1stIter:
            mol1=product1.molecule
            G_MO.add_node(product1,**{'mol':mol1 ,'formula':get_molecular_formula(mol1),'image':molToImage(product1),'level':1,'deltaE':product1.deltaE,'canSmile':Chem.MolToSmiles(product1.molecule, canonical=True), 'isRadical': _is_radical_mol(mol1)})
            # G_Img.add_node(image,**{}'mol':molP, 'formula':get_molecular_formula(molP)})
            G_MO.add_edge(self.parent, product1, **{"Ea":product1.Ea })
        
        level_0_nodes = [node for node, level in G_MO.nodes(data='level') if level == 0
                         ]
        level_1_nodes = [node for node, level in G_MO.nodes(data='level') if level == 1
                         ]


        for node in list(G_MO.nodes()):
            nodeToAdd=[]
            for product2 in self.uniqProd2ndIter:
                if hasattr(product2,'Ea'):
                    # parentMol=product2.parents[-1].molecule
                    mol2=product2.molecule
                    # mol2Parent=Molecule(molecule=Chem.MolFromSmiles(product2.parents[-1]))
                    mol2Parent=product2.parents[-1]
                    canParentMol=Chem.MolToSmiles(mol2Parent.molecule, canonical=True)
                    canReactantMol=Chem.MolToSmiles(node.molecule, canonical=True)
                    if canParentMol==canReactantMol:
                        attr={'mol':mol2 ,'formula':get_molecular_formula(mol2),'image':molToImage(product2),'level':2,'deltaE':product2.deltaE,'canSmile':Chem.MolToSmiles(product2.molecule, canonical=True), 'isRadical': _is_radical_mol(mol2)}
                        nodeToAdd.append((product2,attr))
                        # G_MO.add_node(product2,mol=mol2,formula=get_molecular_formula(mol2),image=molToImage(mol2))
                        G_MO.add_edge(node,product2,**{"Ea":product2.Ea })
            for node2,attrs in nodeToAdd:
                G_MO.add_node(node2, **attrs)

        
        for node in list(G_MO.nodes()):
            nodeToAdd3=[]
            for product3 in self.uniqProd3rdIter:
                if hasattr(product3,'Ea'):
                    # parentMol=product3.parents[-1].molecule
                    mol3=product3.molecule
                    # mol3Parent=Molecule(molecule=Chem.MolFromSmiles(product3.parents[-1]))
                    mol3Parent=product3.parents[-1]
                    canParentMol=Chem.MolToSmiles(mol3Parent.molecule, canonical=True)
                    canReactantMol=Chem.MolToSmiles(node.molecule, canonical=True)
                    if canParentMol==canReactantMol:
                        attr={'mol':mol3 ,'formula':get_molecular_formula(mol3),'image':molToImage(product3),'level':3,'deltaE':product3.deltaE,'canSmile':Chem.MolToSmiles(product3.molecule, canonical=True), 'isRadical': _is_radical_mol(mol3)}
                        nodeToAdd3.append((product3,attr))
                        # G_MO.add_node(product2,mol=mol2,formula=get_molecular_formula(mol2),image=molToImage(mol2))
                        G_MO.add_edge(node,product3,**{"Ea":product3.Ea})
            for node3,attrs in nodeToAdd3:
                G_MO.add_node(node3, **attrs)

        level_2_nodes = [node for node, level in G_MO.nodes(data='level') if level == 2
                         ]
        level_3_nodes = [node for node, level in G_MO.nodes(data='level') if level == 3
                         ]
        print(f"Level 0: {len(level_0_nodes)}, Level 1: {len(level_1_nodes)}, Level 2: {len(level_2_nodes)}, Level 3: {len(level_3_nodes)}")

        level_3_nodes = [node for node, level in G_MO.nodes(data='level') if level == 3]

        # for node in level_3_nodes:
        #     nodeToAdd=[]
        #     for product4 in self.uniProd4thIter:
        #         if hasattr(product4,'Ea'):
        #             parentMol=product4.parents[-1].molecule
        #             mol4=product4.molecule
        #             canParentMol=Chem.MolToSmiles(parentMol, canonical=True)
        #             canReactantMol=Chem.MolToSmiles(node.molecule, canonical=True)
        #             if canParentMol==canReactantMol:
        #                 attr={'mol':mol4 ,'formula':get_molecular_formula(mol4),'image':molToImage(product4),'level':4,'deltaE':product4.deltaE,'canSmile':Chem.MolToSmiles(product4.molecule, canonical=True)}
        #                 nodeToAdd.append((product4,attr))
        #                 # G_MO.add_node(product2,mol=mol2,formula=get_molecular_formula(mol2),image=molToImage(mol2))
        #                 G_MO.add_edge(node,product4,**{"Ea":product4.Ea})
        #     for node4,attrs in nodeToAdd:
        #         G_MO.add_node(node4, **attrs)

        # for node in list(G_MO.nodes()):
        #     nodeToAdd=[]
        #     for product4 in self.uniProd4thIter:
        #         if hasattr(product4,'Ea'):
        #             parentMol=product4.parents[-1].molecule
        #             mol4=product4.molecule
        #             canParentMol=Chem.MolToSmiles(parentMol, canonical=True)
        #             canReactantMol=Chem.MolToSmiles(node.molecule, canonical=True)
        #             if canParentMol==canReactantMol:
        #                 attr={'mol':mol4 ,'formula':get_molecular_formula(mol4),'image':molToImage(product4),'level':4,'deltaE':product4.deltaE,'canSmile':Chem.MolToSmiles(product4.molecule, canonical=True)}
        #                 nodeToAdd.append((product4,attr))
        #                 # G_MO.add_node(product2,mol=mol2,formula=get_molecular_formula(mol2),image=molToImage(mol2))
        #                 G_MO.add_edge(node,product4,**{"Ea":product4.Ea,"RDS": product4.rds})
        #     for node4,attrs in nodeToAdd:
        #         G_MO.add_node(node4, **attrs)

        return G_MO
    
    def findUniqueProducts(self, products):
        """
        Takes a list of enhanced molecule objects and returns a list of unique molecules 
        with the lowest Ea values for each unique SMILES structure.
        """
        from rdkit import Chem

        if not products:
            return []
        
        # Dictionary to store the best molecule for each unique SMILES
        unique_molecules = {}
        
        for product in products:
            try:
                # Get canonical SMILES as the unique identifier
                canonical_smiles = Chem.MolToSmiles(product.molecule, canonical=True)
                
                # Get Ea value, handle missing or None values
                ea_value = getattr(product, 'Ea', float('inf'))
                if ea_value is None:
                    ea_value = float('inf')
                
                # If this SMILES hasn't been seen before, or if this molecule has lower Ea
                if (canonical_smiles not in unique_molecules or 
                    ea_value < getattr(unique_molecules[canonical_smiles], 'Ea', float('inf'))):
                    
                    unique_molecules[canonical_smiles] = product
                    
            except Exception as e:
                print(f"Warning: Error processing molecule {product}: {e}")
                continue
        
        # Convert dictionary values back to list
        unique_products = list(unique_molecules.values())
        
        # Sort by Ea value for consistent ordering (lowest Ea first)
        unique_products.sort(key=lambda x: getattr(x, 'Ea', float('inf')))
        
        print(f"Processed {len(products)} products -> {len(unique_products)} unique products")
        
        return unique_products

    def printUniqueGraph(self,path,title):

        # Add safety check at the beginning
        if not hasattr(self, 'uniqueGraph') or self.uniqueGraph is None:
            print("Error: Graph not initialized!")
            return

        if len(self.uniqueGraph.nodes()) == 0:
            print("Error: Graph has no nodes!")
            return
        
        
        
        # Continue with your existing code...
        pos = pydot_layout(self.uniqueGraph, prog='dot')

        # Get nodes at each level
        nodes_at_level_1 = [node for node, level in self.uniqueGraph.nodes(data='level') if level == 1]
        nodes_at_level_2 = [node for node, level in self.uniqueGraph.nodes(data='level') if level == 2]
        nodes_at_level_3 = [node for node, level in self.uniqueGraph.nodes(data='level') if level == 3]
        nodes_at_level_4 = [node for node, level in self.uniqueGraph.nodes(data='level') if level == 4]  # Add this!

        print(f"Level 2: {len(nodes_at_level_2)}, Level 3: {len(nodes_at_level_3)}, Level 4: {len(nodes_at_level_4)}")

        # Check if nodes have required attributes
        missing_attrs = []
        for node in nodes_at_level_3:
            node_data = self.uniqueGraph.nodes[node]
            required_attrs = ['level', 'formula', 'deltaE']
            for attr in required_attrs:
                if attr not in node_data:
                    missing_attrs.append(f"Node {node} missing '{attr}'")
        
        if missing_attrs:
            print("Warning: Missing attributes:")
            for msg in missing_attrs[:5]:  # Show first 5
                print(f"  {msg}")

        # Spread level-1 nodes to reduce overlap/mushing in dense layers
        level1_img_widths = [self.uniqueGraph.nodes[n]['image'].size[0] if self.uniqueGraph.nodes[n].get('image') is not None else 0 for n in nodes_at_level_1]
        _spread_nodes_horizontally(
            pos,
            nodes_at_level_1,
            min_spacing=35,
            image_widths_px=level1_img_widths,
            width_scale=0.60
        )

        # Level 2 positioning - vertical staggering first
        offset2y = 12
        for j, node in enumerate(nodes_at_level_2):
            pos[node] = (pos[node][0], pos[node][1] + offset2y)
            offset2y = offset2y * (-1)

        # Now apply horizontal spread AFTER vertical staggering
        if nodes_at_level_2:
            level2_img_widths = [self.uniqueGraph.nodes[n]['image'].size[0] if self.uniqueGraph.nodes[n].get('image') is not None else 0 for n in nodes_at_level_2]
            _spread_nodes_horizontally(
                pos,
                nodes_at_level_2,
                min_spacing=150,
                image_widths_px=level2_img_widths,
                width_scale=0.80,
            )

        # Level 3 positioning (move down from level 2)
        if nodes_at_level_2:
            base_y_3 = min(pos[node][1] for node in nodes_at_level_2) - 100  # 20 units below level 2
        else:
            base_y_3 = -15
        
        offset3 = 20
        level3_stories = (-offset3, 0, offset3)
        for i, node in enumerate(nodes_at_level_3):
            stagger = level3_stories[i % 3]
            pos[node] = (pos[node][0], base_y_3 + stagger)

        # Level 4 positioning (move down from level 3) - THIS WAS MISSING!
        if nodes_at_level_3:
            base_y_4 = min(pos[node][1] for node in nodes_at_level_3) - 100  # 20 units below level 3
        else:
            base_y_4 = -40
        
        offset4 = 12
        for i, node in enumerate(nodes_at_level_4):
            stagger = offset4 if i % 2 == 0 else -offset4
            pos[node] = (pos[node][0], base_y_4 + stagger)

        # Rest of your plotting code...
        num_nodes = len(self.uniqProd3rdIter)
        width_per_node = 25
        height_per_level = 15
        figsize = (14* width_per_node, 11* height_per_level)

        # num_nodes = len(self.uniqProd3rdIter)
        # width_per_node = 10
        # height_per_level = 5
        # figsize = (13* width_per_node, 8* height_per_level)

        # Plot the graph
        fig = plt.figure(figsize=figsize)
        plt.title(title,fontsize=150)
        yellow_patch = mpatches.Patch(color='yellow', label='Free-Radical') 
        plt.legend(handles=[yellow_patch],prop={'size':150})
        
        ax = plt.gca()
        ax.set_xticks([])
        ax.set_yticks([])

        # Draw node circles with color by radical status and size matched to image size
        # labels=nx.get_node_attributes(self.graph,'formula')
        image_zoom = 1.6
        node_list = list(self.uniqueGraph.nodes())
        node_colors = ['#fff7cc' if self.uniqueGraph.nodes[n].get('isRadical', False) else '#e8f0ff' for n in node_list]
        node_sizes = [_compute_node_size_from_image(self.uniqueGraph.nodes[n].get('image'), image_zoom*0.5) for n in node_list]
        nx.draw_networkx_nodes(
            self.uniqueGraph,
            pos,
            nodelist=node_list,
            node_color=node_colors,
            node_size=node_sizes,
            node_shape="o",
            edgecolors='#5f6368',
            linewidths=2,
            alpha=0.9
        )

        # Color-code edges based on Ea values
        edges = self.uniqueGraph.edges(data=True)
        
        # Separate edges by Ea ranges
        green_edges = []
        orange_edges = []
        red_edges = []
        gray_edges = []  # For >20 or unknown Ea
        
        for edge in edges:
            source, target, data = edge
            ea_value = data.get('Ea', None)
            
            if ea_value is not None:
                if 0 <= ea_value < 10:
                    green_edges.append((source, target))
                elif 10 <= ea_value < 20:
                    orange_edges.append((source, target))
                elif 20 <= ea_value < 30:
                    red_edges.append((source, target))
                else:  # >= 30
                    gray_edges.append((source, target))
            else:
                gray_edges.append((source, target))
        
        # Draw edges with different colors, reduced width and transparency for overlap visibility
        if green_edges:
            nx.draw_networkx_edges(self.uniqueGraph, pos, edgelist=green_edges, 
                              edge_color='#4caf50', width=10, alpha=1, style='solid', connectionstyle='angle3, angleA=0, angleB=90')
        if orange_edges:
            nx.draw_networkx_edges(self.uniqueGraph, pos, edgelist=orange_edges, 
                              edge_color='#ff9800', width=10, alpha=1, style='solid', connectionstyle='angle3, angleA=0, angleB=90')
        if red_edges:
            nx.draw_networkx_edges(self.uniqueGraph, pos, edgelist=red_edges, 
                              edge_color='#f44336', width=10, alpha=1, style='solid', connectionstyle='angle3, angleA=0, angleB=90')
        if gray_edges:
            nx.draw_networkx_edges(self.uniqueGraph, pos, edgelist=gray_edges, 
                              edge_color='#9e9e9e', width=10, alpha=1, style='solid', connectionstyle='angle3, angleA=0, angleB=90')
        
        # Optional: Add edge labels showing Ea values
        edge_labels = {}
        for source, target, data in self.uniqueGraph.edges(data=True):
            if 'Ea' in data:
                edge_labels[(source, target)] = f"{data['Ea']:.1f}"

        nx.draw_networkx_edge_labels(self.uniqueGraph, pos=pos, edge_labels=edge_labels, 
                                    font_size=100, font_weight='bold',connectionstyle='angle3, angleA=0, angleB=90',
                                    nodelist=node_list,node_size=node_sizes, label_pos=0.65, font_color='black')
        
        # Update legend to include edge color information (matching findConnectedMolecules.py)
        yellow_patch = mpatches.Patch(color='#fff7cc', label='Radical Node')
        blue_patch = mpatches.Patch(color='#e8f0ff', label='Non-Radical Node')
        green_patch = mpatches.Patch(color='#4caf50', label='Ea: 0-10 kcal/mol')
        orange_patch = mpatches.Patch(color='#ff9800', label='Ea: 10-20 kcal/mol')
        red_patch = mpatches.Patch(color='#f44336', label='Ea: 20-30 kcal/mol')
        # gray_patch = mpatches.Patch(color='#9e9e9e', label='Ea: >30 kcal/mol')

        # plt.legend(handles=[yellow_patch, blue_patch, green_patch, orange_patch, red_patch],
        #            prop={'size': 120}, loc='upper left')

        # for node, (x, y) in pos.items():
        #     img = self.graph.nodes[node]['image']
        #     formula = self.graph.nodes[node]['formula']
        #     imagebox = OffsetImage(img, zoom=1)
        #     ab = AnnotationBbox(imagebox, (x, y), frameon=False, box_alignment=(0.5, 0.5))
            # ax.add_artist(ab)
            # ax.text(x, y + 0.21, formula, ha='center', va='center', fontsize=10, color='black')

        # ax.autoscale()
        # plt.savefig('graph2.png')
        # plt.show()
        
        # Add images to nodes
        for node, (x, y) in pos.items():
            formula = self.uniqueGraph.nodes[node]['formula']
            img = self.uniqueGraph.nodes[node]['image']

            # deltaE=f"deltaE :{self.uniqueGraph.nodes[node]['deltaE']}"
            imagebox = OffsetImage(img, zoom=image_zoom)  # Adjust the zoom factor as necessary
            ab = AnnotationBbox(imagebox, (x, y), frameon=False)
            ax.add_artist(ab)
            # ax.text(x, y+7.3 , deltaE, ha='center', va='top', fontsize=30, color='black',weight='bold')
            # ax.text(x, y-7.3, formula, ha='center', va='bottom', fontsize=30, color='black',weight='bold')
        graphFile=os.path.join(path,'Graph.png')
        _save_figure_optimized(fig, graphFile)
        # plt.savefig(graphFile)
        # print(f"Graph saved to {graphFile}")
        plt.close(fig)
        # imgG=Image.open(graphFile)
        # output_path=os.path.join(path,'Graph_lossless.png')
        # imgG.save(output_path, optimize=True, compress_level=9)
        # plt.show()

    def printGraphAllProd(self,path,title):
        
        pos =pydot_layout(self.graph,prog='dot')

        nodes_at_level_3 = [node for node, level in self.graph.nodes(data='level') if level == 3] 
        print(len(nodes_at_level_3))
        
        nodes_at_level_2 = [node for node, level in self.graph.nodes(data='level') if level == 2] 

        # clusters_lev2 = {}
        # for node in nodes_at_level_2:
        #     attribute_value = self.graph.nodes[node]['canSmile']
        #     if attribute_value not in clusters_lev2:
        #         clusters_lev2[attribute_value] = []
        #     clusters_lev2[attribute_value].append(node)
        # print(len(clusters_lev2))
        
        # offset2y =-10 # Adjust this value for more or less staggering
        # offset2x=-10
        # for smile,nodes in clusters_lev2.items():
        #     node0Pos=pos[clusters_lev2[smile][0]]
        #     for i,node in enumerate(clusters_lev2[smile]):
        #         j=-i
        #         offset2x=offset2x*(j)
        #         offset2y=offset2y*(i)
        #         pos[node] = (node0Pos[0]+offset2x,node0Pos[1]+offset2y)
                

        
        # offset2y = -9  # Adjust this value for more or less staggering
        # offset2x=-3
        # for j, node in enumerate(nodes_at_level_2):
        #     pos[node] = (pos[node][0],pos[node][1]+offset2y)
        #     offset2x=offset2x*(-1)
        #     offset2y=offset2y*(-1)

        # offset3 = -9  # Adjust this value for more or less staggering
        # for i, node in enumerate(nodes_at_level_3):
        #     pos[node] = (pos[node][0],offset3)
        #     offset3=offset3*(-1)


        # num_levels = max(y for x, y in pos.values())
        num_nodes = len(self.uniProd3rdIter)
        width_per_node = 15
        height_per_level = 10
        figsize = (18* width_per_node, 10* height_per_level)

        # Plot the graph
        fig = plt.figure(figsize=figsize)
        plt.title(title,fontsize=150)
        yellow_patch = mpatches.Patch(color='yellow', label='Free-Radical') 
        plt.legend(handles=[yellow_patch],prop={'size':150})
        
        ax = plt.gca()
        ax.set_xticks([])
        ax.set_yticks([])

        # Draw the graph without nodes
        # labels=nx.get_node_attributes(self.graph,'formula')

        # clusters = {}
        # for node, data in self.graph.nodes(data=True):
        #     attribute_value = data['canSmile']
        #     if attribute_value not in clusters:
        #         clusters[attribute_value] = []
        #     clusters[attribute_value].append(node)
        
        image_zoom = 1.6
        node_list = list(self.graph.nodes())
        node_colors = ['#fff7cc' if self.graph.nodes[n].get('isRadical', False) else '#e8f0ff' for n in node_list]
        node_sizes = [_compute_node_size_from_image(self.graph.nodes[n].get('image'), image_zoom) for n in node_list]
        nx.draw_networkx_nodes(
            self.graph,
            pos,
            nodelist=node_list,
            node_color=node_colors,
            node_size=node_sizes,
            node_shape="o",
            edgecolors='#5f6368',
            linewidths=2,
            alpha=0.9
        )
       
        nx.draw_networkx_edges(self.graph, pos=pos, node_shape='s', node_size=2000, width=3.5, alpha=0.65)
        # Note: curved edges via _draw_curved_edges could be added here if needed
        nx.draw_networkx_edge_labels(self.graph,pos=pos,font_size=35,font_weight='bold',node_size=2000)
        
        
        
        # for node, (x, y) in pos.items():
        #     img = self.graph.nodes[node]['image']
        #     formula = self.graph.nodes[node]['formula']
        #     imagebox = OffsetImage(img, zoom=1)
        #     ab = AnnotationBbox(imagebox, (x, y), frameon=False, box_alignment=(0.5, 0.5))
            # ax.add_artist(ab)
            # ax.text(x, y + 0.21, formula, ha='center', va='center', fontsize=10, color='black')

        # ax.autoscale()
        # plt.savefig('graph2.png')
        # plt.show()
        
        # Add images to nodes
        for node, (x, y) in pos.items():
            img = self.graph.nodes[node]['image']
            formula = self.graph.nodes[node]['formula']
            deltaE=f"deltaE :{self.graph.nodes[node]['deltaE']}"
            imagebox = OffsetImage(img, zoom=image_zoom)  # Adjust the zoom factor as necessary
            ab = AnnotationBbox(imagebox, (x, y), frameon=False)
            ax.add_artist(ab)
            ax.text(x, y+7.3 , deltaE, ha='center', va='top', fontsize=30, color='black',weight='bold')
            ax.text(x, y-7.3, formula, ha='center', va='bottom', fontsize=30, color='black',weight='bold')
        graphFile=os.path.join(path,'Graph-2.png')

        _save_figure_optimized(fig, graphFile)
        plt.close(fig)
        plt.show()


    def printUniqueGraphOH(self,path,title):

            # Add safety check at the beginning
            if not hasattr(self, 'uniqueGraph') or self.uniqueGraph is None:
                print("Error: Graph not initialized!")
                return

            if len(self.uniqueGraph.nodes()) == 0:
                print("Error: Graph has no nodes!")
                return
            
            
            
            # Continue with your existing code...
            pos = pydot_layout(self.uniqueGraph, prog='dot')

            # Get nodes at each level
            nodes_at_level_1 = [node for node, level in self.uniqueGraph.nodes(data='level') if level == 1]
            nodes_at_level_2 = [node for node, level in self.uniqueGraph.nodes(data='level') if level == 2]
            nodes_at_level_3 = [node for node, level in self.uniqueGraph.nodes(data='level') if level == 3]
            nodes_at_level_4 = [node for node, level in self.uniqueGraph.nodes(data='level') if level == 4]  # Add this!

            print(f"Level 2: {len(nodes_at_level_2)}, Level 3: {len(nodes_at_level_3)}, Level 4: {len(nodes_at_level_4)}")

            # Check if nodes have required attributes
            missing_attrs = []
            for node in nodes_at_level_3:
                node_data = self.uniqueGraph.nodes[node]
                required_attrs = ['level', 'formula', 'deltaE']
                for attr in required_attrs:
                    if attr not in node_data:
                        missing_attrs.append(f"Node {node} missing '{attr}'")
            
            if missing_attrs:
                print("Warning: Missing attributes:")
                for msg in missing_attrs[:5]:  # Show first 5
                    print(f"  {msg}")

            # Spread level-1 nodes to reduce overlap/mushing in dense layers
            level1_img_widths = [self.uniqueGraph.nodes[n]['image'].size[0] if self.uniqueGraph.nodes[n].get('image') is not None else 0 for n in nodes_at_level_1]
            _spread_nodes_horizontally(
                pos,
                nodes_at_level_1,
                min_spacing=60,
                image_widths_px=level1_img_widths,
                width_scale=0.60
            )

            # Level 2 positioning - vertical staggering first
            offset2y = 12
            for j, node in enumerate(nodes_at_level_2):
                pos[node] = (pos[node][0], pos[node][1] + offset2y)
                offset2y = offset2y * (-1)

            # Now apply horizontal spread AFTER vertical staggering
            if nodes_at_level_2:
                level2_img_widths = [self.uniqueGraph.nodes[n]['image'].size[0] if self.uniqueGraph.nodes[n].get('image') is not None else 0 for n in nodes_at_level_2]
                _spread_nodes_horizontally(
                    pos,
                    nodes_at_level_2,
                    min_spacing=150,
                    image_widths_px=level2_img_widths,
                    width_scale=0.80,
                )

            # Level 3 positioning (move down from level 2)
            if nodes_at_level_2:
                base_y_3 = min(pos[node][1] for node in nodes_at_level_2) - 100  # 20 units below level 2
            else:
                base_y_3 = -15
            
            offset3 = 15
            level3_stories = (-offset3, 0, offset3)
            for i, node in enumerate(nodes_at_level_3):
                stagger = level3_stories[i % 3]
                pos[node] = (pos[node][0], base_y_3 + stagger)

            # Level 4 positioning (move down from level 3) - THIS WAS MISSING!
            if nodes_at_level_3:
                base_y_4 = min(pos[node][1] for node in nodes_at_level_3) - 100  # 20 units below level 3
            else:
                base_y_4 = -40
            
            offset4 = 10
            for i, node in enumerate(nodes_at_level_4):
                stagger = offset4 if i % 2 == 0 else -offset4
                pos[node] = (pos[node][0], base_y_4 + stagger)

            # Rest of your plotting code...
            # num_nodes = len(self.uniqProd3rdIter)
            # width_per_node = 25
            # height_per_level = 10
            # figsize = (14* width_per_node, 10* height_per_level)

            num_nodes = len(self.uniqProd3rdIter)
            width_per_node = 13
            height_per_level = 8
            figsize = (13* width_per_node, 8* height_per_level)

            # Plot the graph
            fig = plt.figure(figsize=figsize)
            plt.title(title,fontsize=150)
            yellow_patch = mpatches.Patch(color='yellow', label='Free-Radical') 
            plt.legend(handles=[yellow_patch],prop={'size':60})
            
            ax = plt.gca()
            ax.set_xticks([])
            ax.set_yticks([])

            # Draw node circles with color by radical status and size matched to image size
            # labels=nx.get_node_attributes(self.graph,'formula')
            image_zoom = 1
            node_list = list(self.uniqueGraph.nodes())
            node_colors = ['#fff7cc' if self.uniqueGraph.nodes[n].get('isRadical', False) else '#e8f0ff' for n in node_list]
            node_sizes = [_compute_node_size_from_image(self.uniqueGraph.nodes[n].get('image'), image_zoom * 0.6) for n in node_list]
            nx.draw_networkx_nodes(
                self.uniqueGraph,
                pos,
                nodelist=node_list,
                node_color=node_colors,
                node_size=node_sizes,
                node_shape="o",
                edgecolors='#5f6368',
                linewidths=2,
                alpha=0.9
            )

            # Color-code edges based on Ea values
            edges = self.uniqueGraph.edges(data=True)
            
            # Separate edges by Ea ranges
            green_edges = []
            orange_edges = []
            red_edges = []
            gray_edges = []  # For >20 or unknown Ea
            
            for edge in edges:
                source, target, data = edge
                ea_value = data.get('Ea', None)
                
                if ea_value is not None:
                    if 0 <= ea_value < 10:
                        green_edges.append((source, target))
                    elif 10 <= ea_value < 20:
                        orange_edges.append((source, target))
                    elif 20 <= ea_value < 30:
                        red_edges.append((source, target))
                    else:  # >= 30
                        gray_edges.append((source, target))
                else:
                    gray_edges.append((source, target))
            
            # Draw edges with different colors, reduced width and transparency for overlap visibility
            if green_edges:
                nx.draw_networkx_edges(self.uniqueGraph, pos, edgelist=green_edges, 
                                edge_color='#4caf50', width=7, alpha=1, style='solid', connectionstyle='angle3, angleA=0, angleB=90')
            if orange_edges:
                nx.draw_networkx_edges(self.uniqueGraph, pos, edgelist=orange_edges, 
                                edge_color='#ff9800', width=7, alpha=1, style='solid', connectionstyle='angle3, angleA=0, angleB=90')
            if red_edges:
                nx.draw_networkx_edges(self.uniqueGraph, pos, edgelist=red_edges, 
                                edge_color='#f44336', width=7, alpha=1, style='solid', connectionstyle='angle3, angleA=0, angleB=90')
            if gray_edges:
                nx.draw_networkx_edges(self.uniqueGraph, pos, edgelist=gray_edges, 
                                edge_color='#9e9e9e', width=7, alpha=1, style='solid', connectionstyle='angle3, angleA=0, angleB=90')
            
            # Optional: Add edge labels showing Ea values
            edge_labels = {}
            for source, target, data in self.uniqueGraph.edges(data=True):
                if 'Ea' in data:
                    edge_labels[(source, target)] = f"{data['Ea']:.1f}"

            nx.draw_networkx_edge_labels(self.uniqueGraph, pos=pos, edge_labels=edge_labels, 
                                        font_size=80, font_weight='bold', connectionstyle='angle3, angleA=0, angleB=90',
                                        nodelist=node_list, node_size=node_sizes, label_pos=0.65, font_color='black')
            
            # Update legend to include edge color information
            yellow_patch = mpatches.Patch(color='#fff7cc', label='Radical Node')
            blue_patch = mpatches.Patch(color='#e8f0ff', label='Non-Radical Node')
            green_patch = mpatches.Patch(color='#4caf50', label='Ea: 0-10 kcal/mol')
            orange_patch = mpatches.Patch(color='#ff9800', label='Ea: 10-20 kcal/mol')
            red_patch = mpatches.Patch(color='#f44336', label='Ea: 20-30 kcal/mol')

            plt.legend(handles=[yellow_patch, blue_patch, green_patch, orange_patch, red_patch],
                    prop={'size': 120}, loc='upper left')

            # for node, (x, y) in pos.items():
            #     img = self.graph.nodes[node]['image']
            #     formula = self.graph.nodes[node]['formula']
            #     imagebox = OffsetImage(img, zoom=1)
            #     ab = AnnotationBbox(imagebox, (x, y), frameon=False, box_alignment=(0.5, 0.5))
                # ax.add_artist(ab)
                # ax.text(x, y + 0.21, formula, ha='center', va='center', fontsize=10, color='black')

            # ax.autoscale()
            # plt.savefig('graph2.png')
            # plt.show()
            
            # Add images to nodes
            for node, (x, y) in pos.items():
                img = self.uniqueGraph.nodes[node]['image']
                imagebox = OffsetImage(img, zoom=image_zoom)  # Adjust the zoom factor as necessary
                ab = AnnotationBbox(imagebox, (x, y), frameon=False)
                ax.add_artist(ab)
            graphFile=os.path.join(path,'Graph.png')
            _save_figure_optimized(fig, graphFile)
            plt.close(fig)
            plt.show()

    