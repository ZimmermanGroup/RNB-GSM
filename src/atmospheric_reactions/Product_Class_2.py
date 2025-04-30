from rdkit import Chem
import pickle
import networkx as nx
from rdkit.Chem import rdMolDescriptors, Draw
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from PIL import Image
from io import BytesIO
from pyvis.network import Network
from IPython.display import display, HTML
import os 
import matplotlib.patches as mpatches
from networkx import nx_pydot

from matplotlib.offsetbox import OffsetImage, AnnotationBbox
from networkx.drawing.nx_agraph import graphviz_layout
from networkx.drawing.nx_pydot import pydot_layout
import random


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
                    new_data.append((255, 255,0))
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
    def __init__(self,molecule,product1st,stable1st,uniProd1st,product2nd,stable2nd,uniProd2nd,product3rd,stable3rd,uniProd3rd):
        self.parent=molecule
        self.AllProducts1stIter=product1st
        self.AllProducts2ndIter=product2nd
        self.Allproducts3rdIter=product3rd
        self.stableProducts1stIter=stable1st
        self.stableProducts2ndIter=stable2nd
        self.stableProducts3rdIter=stable3rd
        self.uniProd1stIter=uniProd1st
        self.uniProd2ndIter=uniProd2nd
        self.uniProd3rdIter=uniProd3rd
        self.graph=self.makeGraph()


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
    
    def makeGraph(self):
        G_MO=nx.DiGraph()
        G_Img=nx.DiGraph()
        molP=self.parent.molecule
        image=molToImage(self.parent)
        G_MO.add_node(self.parent, **{'mol':molP, 'formula':get_molecular_formula(molP),'image':image,'deltaE':self.parent.deltaE,'canSmile':Chem.MolToSmiles(molP, canonical=True)})
        # G_Img.add_node(image, **{'mol':molP, 'formula':get_molecular_formula(molP)})
        for product1 in self.uniProd1stIter:
            mol1=product1.molecule
            G_MO.add_node(product1,**{'mol':mol1 ,'formula':get_molecular_formula(mol1),'image':molToImage(product1),'level':1,'deltaE':product1.deltaE,'canSmile':Chem.MolToSmiles(product1.molecule, canonical=True)})
            # G_Img.add_node(image,**{}'mol':molP, 'formula':get_molecular_formula(molP)})
            G_MO.add_edge(self.parent, product1, **{"Ea":product1.Ea ,"RDS": product1.rds})

        for node in list(G_MO.nodes()):
            nodeToAdd=[]
            for product2 in self.uniProd2ndIter:
                if hasattr(product2,'Ea'):
                    parentMol=product2.parents[-1].molecule
                    mol2=product2.molecule
                    canParentMol=Chem.MolToSmiles(parentMol, canonical=True)
                    canReactantMol=Chem.MolToSmiles(node.molecule, canonical=True)
                    if canParentMol==canReactantMol:
                        attr={'mol':mol2 ,'formula':get_molecular_formula(mol2),'image':molToImage(product2),'level':2,'deltaE':product2.deltaE,'canSmile':Chem.MolToSmiles(product2.molecule, canonical=True)}
                        nodeToAdd.append((product2,attr))
                        # G_MO.add_node(product2,mol=mol2,formula=get_molecular_formula(mol2),image=molToImage(mol2))
                        G_MO.add_edge(node,product2,**{"Ea":product2.Ea ,"RDS": product2.rds})
            for node2,attrs in nodeToAdd:
                G_MO.add_node(node2, **attrs)

        for node in list(G_MO.nodes()):
            nodeToAdd=[]
            for product3 in self.uniProd3rdIter:
                if hasattr(product3,'Ea'):
                    parentMol=product3.parents[-1].molecule
                    mol3=product3.molecule
                    canParentMol=Chem.MolToSmiles(parentMol, canonical=True)
                    canReactantMol=Chem.MolToSmiles(node.molecule, canonical=True)
                    if canParentMol==canReactantMol:
                        attr={'mol':mol3 ,'formula':get_molecular_formula(mol3),'image':molToImage(product3),'level':3,'deltaE':product3.deltaE,'canSmile':Chem.MolToSmiles(product3.molecule, canonical=True)}
                        nodeToAdd.append((product3,attr))
                        # G_MO.add_node(product2,mol=mol2,formula=get_molecular_formula(mol2),image=molToImage(mol2))
                        G_MO.add_edge(node,product3,**{"Ea":product3.Ea,"RDS": product3.rds})
            for node3,attrs in nodeToAdd:
                G_MO.add_node(node3, **attrs)
        
        return G_MO
    
    def printGraphUniqueProd(self,path,title):
        
        pos =pydot_layout(self.graph,prog='dot')

        nodes_at_level_3 = [node for node, level in self.graph.nodes(data='level') if level == 3] 
        print(len(nodes_at_level_3))
        
        nodes_at_level_2 = [node for node, level in self.graph.nodes(data='level') if level == 2] 
        
        offset2y = -9  # Adjust this value for more or less staggering
        offset2x=-3
        for j, node in enumerate(nodes_at_level_2):
            pos[node] = (pos[node][0],pos[node][1]+offset2y)
            offset2x=offset2x*(-1)
            offset2y=offset2y*(-1)

        offset3 = -9  # Adjust this value for more or less staggering
        for i, node in enumerate(nodes_at_level_3):
            pos[node] = (pos[node][0],offset3)
            offset3=offset3*(-1)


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

        # # Save the figure
        # plt.savefig("graph.png", bbox_inches='tight')
        # plt.close()

        # net = Network(notebook=True,
        #       cdn_resources='in_line',
        #       height='1000px',
        #       width='100%',
        #       )
        # net.from_nx(self.graph)
        # ## you can either show buttons, or set options
        # # net.show_buttons(filter_=['nodes'])
        # # net.set_options(options)
        # net.show('g.html')
        # display(HTML('g.html'))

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


     
        