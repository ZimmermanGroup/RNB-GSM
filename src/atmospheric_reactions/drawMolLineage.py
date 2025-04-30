from rdkit import Chem
from rdkit.Chem import Draw
from rdkit.Chem import rdMolDescriptors
import matplotlib.pyplot as plt
import networkx as nx
from matplotlib.offsetbox import OffsetImage, AnnotationBbox
from PIL import Image
import io
import os
from networkx.drawing.nx_agraph import graphviz_layout
from io import BytesIO

def convert_mol_to_image(mol, size=(200, 200)):
    # img = Draw.MolToImage(mol)
    # img_buf = io.BytesIO()
    # img.save(img_buf, format='PNG')
    # img_buf.seek(0)
    # img = Image.open(img_buf)
    # img.thumbnail(size, Image.Resampling.LANCZOS)
    img = Draw.MolToImage(mol, size=(300, 300), kekulize=True)
    with BytesIO() as img_buffer:
        img.save(img_buffer, format="PNG")
        img_buffer.seek(0)
        image = Image.open(img_buffer).convert("RGBA")
        return image
    # return img

def get_molecular_formula(mol):
    return rdMolDescriptors.CalcMolFormula(mol)

def getLineage(parents):
    molecule_list=[mol.molecule for mol in parents ]
    G = nx.DiGraph()
    pos = {}

    for i, mol in enumerate(molecule_list):
        G.add_node(i, molecule=mol, formula=get_molecular_formula(mol))
        # if i!=0 and i!=len(molecule_list):
        
        # G.add_edges_from([(i-1, i)],weight=20)
    
    # Adding edges with arrows to represent predecessor-successor relationships
    for i in range(len(molecule_list)-1):
        G.add_edge(i,i+1)
    
        
    
    
    # # Positioning nodes in a vertical line
    pos = {i: (0, -i) for i in range(len(molecule_list))}
    

    # Draw the network
    plt.figure(figsize=(4, 4* len(molecule_list)))
    nx.draw_networkx_nodes(G, pos, node_size=300,edgecolors='none')
    # nx.draw_networkx_edges(G,pos,arrowstyle='->',arrowsize=20)
    nx.draw_networkx_edges(G, pos, arrowstyle='->', edge_color='black')

    # pos = graphviz_layout(G, prog="dot")

    # num_levels = max(y for x, y in pos.values())
    # num_nodes = len(G.nodes)
    # width_per_node = 2
    # height_per_level = 2
    # figsize = (num_nodes * width_per_node, num_levels * height_per_level)

    # # Plot the graph
    # plt.figure(figsize=figsize)
    # ax = plt.gca()
    # ax.set_xticks([])
    # ax.set_yticks([])

    # Draw the graph without nodes
    # nx.draw(G, pos, with_labels=False, node_color='white', edge_color='black', node_size=1000, ax=ax)


    # Draw the molecule images and formulas at their respective positions
    ax = plt.gca()
    # nx.draw(G, pos, with_labels=False, node_color='white', edge_color='black', node_size=1000, ax=ax)
    name=get_molecular_formula(molecule_list[-1])
    for node, (x, y) in pos.items():
        mol = molecule_list[node]
        img = convert_mol_to_image(mol)
        formula = get_molecular_formula(mol)
        imagebox = OffsetImage(img, zoom=0.65)
        ab = AnnotationBbox(imagebox, (x, y), frameon=False, box_alignment=(0.5, 0.5))
        ax.add_artist(ab)
        ax.text(x, y + 0.30, formula, ha='center', va='center', fontsize=20, color='black')

    ax.set_axis_off()
    ax.autoscale()
    # plt.show()
    if os.path.exists(name+'.png'):
        i = 1
        while True:
            new_filename = f"{name}_{i}"
            if not os.path.exists(new_filename+'.png'):
                plt.savefig(new_filename)
                break
            i += 1
    else:
        plt.savefig(name)
        pass  # Create the file
    plt.close() 
    

if __name__ == "__main__":
    # Example usage
    smiles_list = ["CCO", "CCCO", "CCCCO", "CC(C)CO"]
    molecule_list = [Chem.MolFromSmiles(smiles) for smiles in smiles_list]

    getLineage(molecule_list)