from rdkit import Chem
import pickle
import networkx as nx
from rdkit.Chem import rdMolDescriptors, Draw
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from PIL import Image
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

def molToImage(molecule):
    """
    Create an image of a molecule with a transparent background.

    Args:
        molecule: RDKit molecule object.
        size (tuple): Size of the image (width, height).

    Returns:
        Image: PIL Image object with a transparent background.
    """
    # Generate the image with RDKit
    img = Draw.MolsToGridImage(mols=[molecule.molecule],molsPerRow=1, subImgSize=(200,200))
    #legends=[f"{get_molecular_formula(molecule.molecule)},DelE:{molecule.deltaE}"


    # Paste the molecule image onto the background with transparency
    # img = img.convert("RGBA")
    
    # Save the image to a buffer with a transparent background

    isRadical=False

    for atom in molecule.molecule.GetAtoms():
        if atom.GetNumRadicalElectrons() >0:
            isRadical=True

    if isRadical==True:
        with BytesIO() as img_buffer:
            img.save(img_buffer, format="PNG")
            img_buffer.seek(0)
            image = Image.open(img_buffer).convert("RGBA")
            
            # Make the background transparent
            datas = image.getdata()
            new_data = []
            for item in datas:
                # Change pure white to transparent
                if item[:3] == (255, 255, 255):
                    new_data.append((255, 255,153))
                else:
                    new_data.append(item)
            
            # Update image data
            img.putdata(new_data)
        return img
   
    elif isRadical==False:
        with BytesIO() as img_buffer:
            img.save(img_buffer, format="PNG")
            img_buffer.seek(0)
            image = Image.open(img_buffer).convert("RGBA")
            
            # Make the background transparent
            datas = image.getdata()
            new_data = []
            for item in datas:
                # Change pure white to transparent
                if item[:3] == (255, 255, 255):
                    new_data.append((255, 255,255))
                else:
                    new_data.append(item)
            
            # Update image data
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
        G_MO.add_node(self.parent, **{'mol':molP, 'formula':get_molecular_formula(molP),'image':image,'level':0,'deltaE':self.parent.deltaE,'canSmile':Chem.MolToSmiles(molP, canonical=True)})
        # G_Img.add_node(image, **{'mol':molP, 'formula':get_molecular_formula(molP)})
        for product1 in self.uniqProd1stIter:
            mol1=product1.molecule
            G_MO.add_node(product1,**{'mol':mol1 ,'formula':get_molecular_formula(mol1),'image':molToImage(product1),'level':1,'deltaE':product1.deltaE,'canSmile':Chem.MolToSmiles(product1.molecule, canonical=True)})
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
                        attr={'mol':mol2 ,'formula':get_molecular_formula(mol2),'image':molToImage(product2),'level':2,'deltaE':product2.deltaE,'canSmile':Chem.MolToSmiles(product2.molecule, canonical=True)}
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
                        attr={'mol':mol3 ,'formula':get_molecular_formula(mol3),'image':molToImage(product3),'level':3,'deltaE':product3.deltaE,'canSmile':Chem.MolToSmiles(product3.molecule, canonical=True)}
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

        offset2x = 10
        for j, node in enumerate(nodes_at_level_1):
            pos[node] = (pos[node][0]+offset2x, pos[node][1])
            offset2x = offset2x * (-1)

        # Level 2 positioning
        offset2y = 12
        for j, node in enumerate(nodes_at_level_2):
            pos[node] = (pos[node][0], pos[node][1] + offset2y)
            offset2y = offset2y * (-1)

        # Level 3 positioning (move down from level 2)
        if nodes_at_level_2:
            base_y_3 = min(pos[node][1] for node in nodes_at_level_2) - 100  # 20 units below level 2
        else:
            base_y_3 = -15
        
        offset3 = 12  # Use positive offset for alternating
        for i, node in enumerate(nodes_at_level_3):
            stagger = offset3 if i % 2 == 0 else -offset3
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
        height_per_level = 10
        figsize = (14* width_per_node, 10* height_per_level)

        # num_nodes = len(self.uniqProd3rdIter)
        # width_per_node = 10
        # height_per_level = 5
        # figsize = (13* width_per_node, 8* height_per_level)

        # Plot the graph
        plt.figure(figsize=figsize)
        plt.title(title,fontsize=150)
        yellow_patch = mpatches.Patch(color='yellow', label='Free-Radical') 
        plt.legend(handles=[yellow_patch],prop={'size':150})
        
        ax = plt.gca()
        ax.set_xticks([])
        ax.set_yticks([])

        # Draw the graph without nodes
        # labels=nx.get_node_attributes(self.graph,'formula')
        nx.draw_networkx_nodes(self.uniqueGraph, pos, node_color='blue', node_size=2000,node_shape="s")

        # Color-code edges based on Ea values
        edges = self.uniqueGraph.edges(data=True)
        
        # Separate edges by Ea ranges
        green_edges = []
        orange_edges = []
        red_edges = []
        default_edges = []  # For edges without Ea attribute
        
        for edge in edges:
            source, target, data = edge
            ea_value = data.get('Ea', None)
            
            if ea_value is not None:
                if 0 <= ea_value < 10:
                    green_edges.append((source, target))
                elif 10 <= ea_value < 18:
                    orange_edges.append((source, target))
                elif ea_value >= 18:
                    red_edges.append((source, target))
                else:
                    default_edges.append((source, target))
            else:
                default_edges.append((source, target))
        
        # Draw edges with different colors
        if green_edges:
            nx.draw_networkx_edges(self.uniqueGraph, pos, edgelist=green_edges, 
                              edge_color='green', width=6, alpha=1,style='solid')
        if orange_edges:
            nx.draw_networkx_edges(self.uniqueGraph, pos, edgelist=orange_edges, 
                              edge_color='orange', width=4, alpha=1,style='dashed')
        if red_edges:
            nx.draw_networkx_edges(self.uniqueGraph, pos, edgelist=red_edges, 
                              edge_color='red', width=2, alpha=1,style='-.')
        if default_edges:
            nx.draw_networkx_edges(self.uniqueGraph, pos, edgelist=default_edges, 
                              edge_color='black', width=2, alpha=0.6)
        
        # Optional: Add edge labels showing Ea values
        edge_labels = {}
        for source, target, data in self.uniqueGraph.edges(data=True):
            if 'Ea' in data:
                edge_labels[(source, target)] = f"{data['Ea']:.1f}"

        nx.draw_networkx_edge_labels(self.uniqueGraph, pos=pos, edge_labels=edge_labels, 
                                    font_size=50, font_weight='bold')
        
        # Update legend to include edge color information
        yellow_patch = mpatches.Patch(color='yellow', label='Free-Radical')
        green_patch = mpatches.Patch(color='green', label='Ea: 0-10 kcal/mol')
        orange_patch = mpatches.Patch(color='orange', label='Ea: 10-18 kcal/mol')
        red_patch = mpatches.Patch(color='red', label=f'Ea: 18-20 kcal/mol')

        plt.legend(handles=[yellow_patch, green_patch, orange_patch, red_patch],
                   prop={'size': 120}, loc='upper right')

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

            deltaE=f"deltaE :{self.uniqueGraph.nodes[node]['deltaE']}"
            imagebox = OffsetImage(img, zoom=1.5)  # Adjust the zoom factor as necessary
            ab = AnnotationBbox(imagebox, (x, y), frameon=False)
            ax.add_artist(ab)
            ax.text(x, y+7.3 , deltaE, ha='center', va='top', fontsize=30, color='black',weight='bold')
            ax.text(x, y-7.3, formula, ha='center', va='bottom', fontsize=30, color='black',weight='bold')
        graphFile=os.path.join(path,'Graph.png')
        plt.savefig(graphFile)
        plt.show()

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
        plt.figure(figsize=figsize)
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
        
        nx.draw_networkx_nodes(self.graph, pos, node_color='blue', node_size=2000,node_shape="s")
       
        nx.draw_networkx_edges(self.graph,pos=pos,node_shape='s',node_size=2000)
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
            imagebox = OffsetImage(img, zoom=1.6)  # Adjust the zoom factor as necessary
            ab = AnnotationBbox(imagebox, (x, y), frameon=False)
            ax.add_artist(ab)
            ax.text(x, y+7.3 , deltaE, ha='center', va='top', fontsize=30, color='black',weight='bold')
            ax.text(x, y-7.3, formula, ha='center', va='bottom', fontsize=30, color='black',weight='bold')
        graphFile=os.path.join(path,'Graph-2.png')
        plt.savefig(graphFile)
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

            offset2x = 0
            for j, node in enumerate(nodes_at_level_1):
                pos[node] = (pos[node][0]+offset2x, pos[node][1])
                offset2x = offset2x * (-1)

            # Level 2 positioning
            offset2y = 0
            for j, node in enumerate(nodes_at_level_2):
                pos[node] = (pos[node][0], pos[node][1] + offset2y)
                offset2y = offset2y * (-1)

            # Level 3 positioning (move down from level 2)
            if nodes_at_level_2:
                base_y_3 = min(pos[node][1] for node in nodes_at_level_2) - 100  # 20 units below level 2
            else:
                base_y_3 = -15
            
            offset3 = 0  # Use positive offset for alternating
            for i, node in enumerate(nodes_at_level_3):
                stagger = offset3 if i % 2 == 0 else -offset3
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
            plt.figure(figsize=figsize)
            plt.title(title,fontsize=150)
            yellow_patch = mpatches.Patch(color='yellow', label='Free-Radical') 
            plt.legend(handles=[yellow_patch],prop={'size':60})
            
            ax = plt.gca()
            ax.set_xticks([])
            ax.set_yticks([])

            # Draw the graph without nodes
            # labels=nx.get_node_attributes(self.graph,'formula')
            nx.draw_networkx_nodes(self.uniqueGraph, pos, node_color='blue', node_size=2000,node_shape="s")

            # Color-code edges based on Ea values
            edges = self.uniqueGraph.edges(data=True)
            
            # Separate edges by Ea ranges
            green_edges = []
            orange_edges = []
            red_edges = []
            default_edges = []  # For edges without Ea attribute
            
            for edge in edges:
                source, target, data = edge
                ea_value = data.get('Ea', None)
                
                if ea_value is not None:
                    if 0 <= ea_value < 10:
                        green_edges.append((source, target))
                    elif 10 <= ea_value < 18:
                        orange_edges.append((source, target))
                    elif ea_value >= 18:
                        red_edges.append((source, target))
                    else:
                        default_edges.append((source, target))
                else:
                    default_edges.append((source, target))
            
            # Draw edges with different colors
            if green_edges:
                nx.draw_networkx_edges(self.uniqueGraph, pos, edgelist=green_edges, 
                                edge_color='green', width=6, alpha=1,style='solid')
            if orange_edges:
                nx.draw_networkx_edges(self.uniqueGraph, pos, edgelist=orange_edges, 
                                edge_color='orange', width=5, alpha=1,style='dashed')
            if red_edges:
                nx.draw_networkx_edges(self.uniqueGraph, pos, edgelist=red_edges, 
                                edge_color='red', width=5, alpha=1,style='-.')
            if default_edges:
                nx.draw_networkx_edges(self.uniqueGraph, pos, edgelist=default_edges, 
                                edge_color='black', width=2, alpha=0.6)
            
            # Optional: Add edge labels showing Ea values
            edge_labels = {}
            for source, target, data in self.uniqueGraph.edges(data=True):
                if 'Ea' in data:
                    edge_labels[(source, target)] = f"{data['Ea']:.1f}"

            nx.draw_networkx_edge_labels(self.uniqueGraph, pos=pos, edge_labels=edge_labels, 
                                        font_size=50, font_weight='bold')
            
            # Update legend to include edge color information
            yellow_patch = mpatches.Patch(color='yellow', label='Free-Radical')
            green_patch = mpatches.Patch(color='green', label='Ea: 0-10 kcal/mol')
            orange_patch = mpatches.Patch(color='orange', label='Ea: 10-18 kcal/mol')
            red_patch = mpatches.Patch(color='red', label=f'Ea: 18-20 kcal/mol')

            plt.legend(handles=[yellow_patch, green_patch, orange_patch, red_patch],
                    prop={'size': 60}, loc='upper right')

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

                deltaE=f"ΔE :{self.uniqueGraph.nodes[node]['deltaE']}"
                imagebox = OffsetImage(img, zoom=1.5)  # Adjust the zoom factor as necessary
                ab = AnnotationBbox(imagebox, (x, y), frameon=False)
                ax.add_artist(ab)
                ax.text(x, y+15.3 , deltaE, ha='center', va='top', fontsize=40, color='black',weight='bold')
                ax.text(x, y-15.3, formula, ha='center', va='bottom', fontsize=40, color='black',weight='bold')
            graphFile=os.path.join(path,'Graph.png')
            plt.savefig(graphFile)
            plt.show()

    