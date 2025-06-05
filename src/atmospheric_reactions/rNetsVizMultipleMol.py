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


import rnets
from rnets import parser
from rnets import plotter
from rnets.struct import Network, Compound, Reaction
from rnets.addons.colorbar import ColorbarCfg 
from rnets.chemistry import ChemCfg
from rnets.colors.colorschemes import PLASMA
from rnets.plotter.utils import GraphCfg, EdgeCfg, NodeCfg
# from rnets.struct import Network, Compound, Reaction
# from rnets.plotter.thermo import build_dotgraph
import subprocess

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
    # img = Draw.MolsToGridImage(mols=[molecule.molecule],molsPerRow=1, subImgSize=(300,300))

    mol=molecule.molecule
    rdDepictor.Compute2DCoords(mol)
    rdDepictor.StraightenDepiction(mol)
    d2d = Draw.MolDraw2DCairo(300,300)

    dopts = d2d.drawOptions()
# use a custom palette where C is purple
    # dopts.useCDKAtomPalette()
    dopts.updateAtomPalette({6:(.7,0,.7)})

    d2d.DrawMolecule(mol)
    d2d.FinishDrawing()
    bio = BytesIO(d2d.GetDrawingText())
    img=Image.open(bio)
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
                    new_data.append((255, 255,0,0))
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
                    new_data.append((255, 255,255,0))
                else:
                    new_data.append(item)
            
            # Update image data
            img.putdata(new_data)
            
        return img

def load_molecules_from_pickle(pickle_path: str) -> List[Any]:
    """
    Load molecule objects from a pickle file.
    Handles both single molecule and list of molecules stored in pickle file.
    
    Args:
        pickle_path (str): Path to the pickle file
        
    Returns:
        List[Any]: List of molecule objects
    
    Raises:
        FileNotFoundError: If pickle file doesn't exist
        pickle.UnpicklingError: If file is corrupted or invalid
    """
    data=[]
    try:
        with open(pickle_path, 'rb') as f:
            while True:
                try:
                    data.append(pickle.load(f))
                except EOFError:
                    break
            # data = pickle.load(f)
            
            # Handle different types of stored data
            if isinstance(data, list):
                molecules = data
            elif isinstance(data, dict):
                # If it's a dictionary of molecules
                molecules = list(data.values())
            else:
                # If it's a single molecule
                molecules = [data]
            
            # Print summary of loaded molecules
            print(f"Loaded {len(molecules)} molecules from {pickle_path}")
            if molecules:
                print(f"First molecule SMILES: {molecules[0].smile}")
                if len(molecules) > 1:
                    print(f"Last molecule SMILES: {molecules[-1].smile}")
                
                # Print some statistics about the loaded molecules
                has_parents = sum(1 for mol in molecules if hasattr(mol, 'parents') and mol.parents)
                has_Ea = sum(1 for mol in molecules if hasattr(mol, 'Ea') and mol.Ea is not None)
                has_deltaE = sum(1 for mol in molecules if hasattr(mol, 'deltaE') and mol.deltaE is not None)
                
                print(f"Statistics:")
                print(f"  Molecules with parents: {has_parents}")
                print(f"  Molecules with Ea: {has_Ea}")
                print(f"  Molecules with deltaE: {has_deltaE}")
            else:
                print("Warning: No molecules found in file")
            
            return molecules
            
    except FileNotFoundError:
        print(f"Error: Pickle file not found at {pickle_path}")
        sys.exit(1)
    except pickle.UnpicklingError:
        print(f"Error: Invalid or corrupted pickle file at {pickle_path}")
        sys.exit(1)
    except AttributeError as e:
        print(f"Error: Loaded object(s) missing required attributes: {str(e)}")
        sys.exit(1)
    except Exception as e:
        print(f"Unexpected error loading pickle file: {str(e)}")
        sys.exit(1)

class MoleculePathway:
    """Class to store molecule information with its reaction pathway."""
    def __init__(self, molecule, iteration: int):
        self.molecule = molecule
        self.iteration = iteration
        self.smile = molecule.smile
        self.parents = [molecule.parents[-1]] if hasattr(molecule, 'parents') and molecule.parents else []
        self.Ea = molecule.Ea if hasattr(molecule, 'Ea') else None
        self.deltaE = molecule.deltaE if hasattr(molecule, 'deltaE') else None
        self.optimal_parent = None
        self.molFormula = None

def find_optimal_parent(pathway: MoleculePathway, possible_parents: Set[MoleculePathway]) -> MoleculePathway:
    """
    Find the parent pathway with the lowest activation barrier (Ea).
    
    Args:
        pathway: Current molecule pathway
        possible_parents: Set of possible parent pathways
        
    Returns:
        MoleculePathway: Parent pathway with lowest Ea, or None if no valid parents
    """
    min_Ea = inf
    optimal_parent = None
    
    for parent in possible_parents:
        parent_Ea = parent.Ea if parent.Ea is not None else 0
        
        if parent_Ea < min_Ea:
            min_Ea = parent_Ea
            optimal_parent = parent
            
    if optimal_parent:
        print(f"Selected optimal parent for {pathway.smile}: {optimal_parent.smile} (Ea = {min_Ea if min_Ea != inf else 'None'})")
    
    return optimal_parent

def process_iterations(root_file: str, iteration_files: List[str]) -> Tuple[List[MoleculePathway], Dict[str, List[MoleculePathway]], Dict[str, Set[MoleculePathway]]]:
    """Process molecules and determine optimal pathways based on activation barriers."""
    ordered_pathways = []
    smile_pathways = defaultdict(list)
    all_parent_connections = defaultdict(set)
    
    # Track formula occurrences to ensure uniqueness
    formula_by_smile = {}
    formula_counter = defaultdict(int)
    
    # Helper function to get unique molecular formula
    def get_unique_formula(mol, smile):
        # If we've seen this smile before, return the cached formula
        if smile in formula_by_smile:
            return formula_by_smile[smile]
            
        # Otherwise calculate new formula
        base_formula = rdMolDescriptors.CalcMolFormula(mol.molecule)
        formula_counter[base_formula] += 1
        
        # If this is the first occurrence, use the base formula
        if formula_counter[base_formula] == 1:
            unique_formula = base_formula
        else:
            # Otherwise append a counter
            unique_formula = f"{base_formula}_{formula_counter[base_formula]}"
            
        # Cache the result for future use
        formula_by_smile[smile] = unique_formula
        return unique_formula
    
    # Process root molecule(s) - iteration 0
    print(f"\nProcessing root molecule file: {root_file}")
    root_molecules = load_molecules_from_pickle(root_file)
    for mol in root_molecules:
        pathway = MoleculePathway(mol, iteration=0)
        pathway.molFormula = get_unique_formula(mol, mol.smile)
        ordered_pathways.append(pathway)
        smile_pathways[mol.smile].append(pathway)
    
    # Process each iteration file in order
    for iter_num, iter_file in enumerate(iteration_files, 1):
        print(f"\nProcessing iteration {iter_num} file: {iter_file}")
        iter_molecules = load_molecules_from_pickle(iter_file)
        
        for mol in iter_molecules:
            print(f"Processing molecule from iteration {iter_num}: {len(mol.parents)}")
            pathway = MoleculePathway(mol, iteration=iter_num)
            pathway.molFormula = get_unique_formula(mol, mol.smile)
            
            # Find all possible parents from previous iterations
            all_possible_parents = set()
            for parent in pathway.parents:
                # Add check for smile attribute and generate if missing
                if not hasattr(parent, 'smile'):
                    try:
                        # Generate SMILES from parent molecule's structure
                        parent.smile = Chem.MolToSmiles(parent)
                        print(f"Generated SMILES for parent: {parent.smile}")
                    except Exception as e:
                        print(f"Warning: Could not generate SMILES for parent molecule: {str(e)}")
                        continue
                        
                if parent.smile in smile_pathways:
                    all_possible_parents.update(smile_pathways[parent.smile])
            
            # Find optimal parent based on activation barrier
            optimal_parent = find_optimal_parent(pathway, all_possible_parents)
            pathway.optimal_parent = optimal_parent
            
            # Store all parent connections for reference
            all_parent_connections[pathway.smile].update(all_possible_parents)
            
            ordered_pathways.append(pathway)
            smile_pathways[mol.smile].append(pathway)
    
    # Print pathway statistics
    print("\nPathway Analysis:")
    for smile, pathways in smile_pathways.items():
        if len(all_parent_connections[smile]) > 0:
            print(f"\nMolecule {smile}:")
            print(f"Molecular formula: {pathways[0].molFormula}")
            
            # Group all possible parents by their Ea values
            parents_by_Ea = defaultdict(list)
            for parent in all_parent_connections[smile]:
                for pathway in pathways:
                    if pathway.Ea is not None:
                        parents_by_Ea[pathway.Ea].append(parent.smile)
            
            if parents_by_Ea:
                print("Parent molecules by activation barrier:")
                for Ea, parent_smiles in sorted(parents_by_Ea.items()):
                    print(f"  Ea = {round(Ea, 2)}: {len(set(parent_smiles))} parent(s)")
                
                # Print optimal pathway
                optimal_pathway = min(pathways, key=lambda p: p.Ea if p.Ea is not None else 0)
                print(f"Selected optimal pathway: Ea = {round(optimal_pathway.Ea, 2) if optimal_pathway.Ea is not None else 'None'}")
    
    return ordered_pathways, smile_pathways, all_parent_connections

def create_compounds_csv(pathways: List[MoleculePathway], smile_pathways: Dict[str, List[MoleculePathway]], 
                        output_file: str = 'compounds.csv', key=None) -> Dict[str, int]:
    """Create compounds.csv using optimal pathways."""
    compoundsCSV = []
    compoundsNw = []
    
    # Get the directory from the output file
    assets_dir = os.path.dirname(output_file)
    
    # Track molecule formula occurrences
    formula_counter = {}
    
    idx_counter = 1
    
    # Process molecules in order of iterations
    for pathway in pathways:
        # Use molecular formula for image naming
        mol_formula = pathway.molFormula
        img_name = mol_formula
            
        # Create image path with sanitized name
        img_name = "".join(c if c.isalnum() or c in "()-_" else "_" for c in img_name)
        imgPath = os.path.join(os.path.dirname(os.path.dirname(output_file)), "assets", f"{img_name}.png")
        
        # Check if the image already exists
        if not os.path.exists(imgPath):
            img = molToImage(pathway.molecule)
            img.save(imgPath)

        # Use relative path for the CSV
        img_rel_path = f"assets/{img_name}.png"

        if key=='Struct':
            # Use the unique formula for the CSV    
            compoundsCSV.append({
                'name': pathway.molFormula,
                'energy': round(pathway.deltaE if pathway.deltaE is not None else 0.0, 2),
                'idx': idx_counter,
                'iteration': pathway.iteration,
                'Ea': round(pathway.Ea, 2) if pathway.Ea is not None else None,
                'optimal_parent': pathway.optimal_parent.smile if pathway.optimal_parent else None,
                'opts': f'image="{imgPath}"'
            })

            idx_counter += 1
   
            with open(output_file, 'w', newline='') as f:
                f.write("name,energy,opts\n")
                for compound in compoundsCSV:
                    f.write(f"{compound['name']},{compound['energy']},{compound['opts']}\n")

        elif key=='MolForm':
            compoundsCSV.append({
                'name': rdMolDescriptors.CalcMolFormula(pathway.molecule.molecule),
                'energy': round(pathway.deltaE if pathway.deltaE is not None else 0.0, 2),
                'idx': idx_counter,
                'iteration': pathway.iteration,
                'Ea': round(pathway.Ea, 2) if pathway.Ea is not None else None,
                'optimal_parent': pathway.optimal_parent.smile if pathway.optimal_parent else None,
                'opts': f'image="{imgPath}"'
            })

            idx_counter += 1
   
            with open(output_file, 'w', newline='') as f:
                f.write("name,energy\n")
                for compound in compoundsCSV:
                    f.write(f"{compound['name']},{compound['energy']}\n")
    
    return {compound['name']: compound['idx'] for compound in compoundsCSV}

def create_reactions_csv(pathways: List[MoleculePathway], smile_to_idx: Dict[str, int], 
                        all_parent_connections: Dict[str, Set[MoleculePathway]],
                        output_file: str = 'reactions.csv',key=None):
    """Create reactions.csv using optimal pathways."""
    reactions = []
    reaction_idx = 1
    
    # Track processed reactions to avoid duplicates
    processed_reactions = set()

    formula_counter = {}
    
    for pathway in pathways:
        if pathway.optimal_parent is not None:
            reaction_key = (pathway.optimal_parent.smile, pathway.smile)

            if key=='Struct':
                if reaction_key not in processed_reactions:
                    reactions.append({
                        # 'cleft': rdMolDescriptors.CalcMolFormula(pathway.optimal_parent.molecule.molecule),
                        # 'cright': rdMolDescriptors.CalcMolFormula(pathway.molecule.molecule),
                        'cleft': pathway.optimal_parent.molFormula,
                        'cright': pathway.molFormula,
                        'direction': str('->'),
                        'energy': pathway.Ea if pathway.Ea is not None else 0.0,
                        'idx': reaction_idx,
                        'iteration': pathway.iteration,
                        'parent_iteration': pathway.optimal_parent.iteration,
                        'name':f'R{reaction_idx}',
                        'opts':f'label="{pathway.Ea}"'
                    })
                    processed_reactions.add(reaction_key)
                    reaction_idx += 1
            elif key=='MolForm':
                if reaction_key not in processed_reactions:
                    reactions.append({
                        'cleft': rdMolDescriptors.CalcMolFormula(pathway.optimal_parent.molecule.molecule),
                        'cright': rdMolDescriptors.CalcMolFormula(pathway.molecule.molecule),
                        # 'cleft': pathway.optimal_parent.molFormula,
                        # 'cright': pathway.molFormula,
                        'direction': str('->'),
                        'energy': pathway.Ea if pathway.Ea is not None else 0.0,
                        'idx': reaction_idx,
                        'iteration': pathway.iteration,
                        'parent_iteration': pathway.optimal_parent.iteration,
                        'name':f'R{reaction_idx}',
                        'opts':f'label="{pathway.Ea}"'
                    })
                    processed_reactions.add(reaction_key)
                    reaction_idx += 1

    
    with open(output_file, 'w', newline='') as f:
        f.write("cleft,cright,energy,direction,name,opts\n")
        for compound in reactions:
            # f.write(f"{compound['name']},{compound['energy']},{compound['opts']}\n")
            f.write(f"{compound['cleft']},{compound['cright']},{compound['energy']},{compound['direction']},{compound['name']},{compound['opts']}\n")

def visualize(compounds_file: str, reactions_file: str, keywords: str = None, output_prefix: str = "Graph"):
    """Visualize the network using rnets."""
    # Load the network from the CSV files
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
    
    if keywords=='MolForm':
        colorbar_cfg = ColorbarCfg()
        chem_cfg = ChemCfg(e_units='kcal/mol')
        edge_cfg=EdgeCfg(opts={'fontsize':'20'})
        graph_cfg = GraphCfg(edge=edge_cfg)

        graph=plotter.thermo.build_dotgraph(network,colorbar_cfg=colorbar_cfg,
                                            chem_cfg=chem_cfg,graph_cfg=graph_cfg)
                                            
        # Use os.path.join to create paths properly
        dot_file = f"{output_prefix}_molForm.dot"
        with open(dot_file, 'w', encoding="utf8") as of:
            of.write(str(graph))

        # Generating a PNG from the created .dot file
        png_file = f"{output_prefix}_molForm.png"
        subprocess.run(f'dot -Tpng {dot_file} -o {png_file}', shell=True)
    
    elif keywords=='MolStruc':
        colorbar_cfg = ColorbarCfg(width=2)
        chem_cfg = ChemCfg(e_units='kcal/mol')
        node_cfg=NodeCfg(opts={'size':'50','labelloc':'b','fontsize':'20'})
        edge_cfg=EdgeCfg(width=3,opts={'fontsize':'30'})
        graph_cfg = GraphCfg(colorscheme=PLASMA,opts={'size':'100','ratio':'0.4','newrank':'true','pack':'true'},
                             edge=edge_cfg,node=node_cfg)
        
        graph=plotter.thermo.build_dotgraph(network,colorbar_cfg=colorbar_cfg,
                                            chem_cfg=chem_cfg,graph_cfg=graph_cfg)
        
        # Use os.path.join to create paths properly
        dot_file = f"{output_prefix}_MolStruct.dot"
        with open(dot_file, 'w', encoding="utf8") as of:
            of.write(str(graph))

        # Generating a PNG from the created .dot file
        png_file = f"{output_prefix}_MolStruct.png"
        subprocess.run(f'dot -Tpng {dot_file} -o {png_file}', shell=True)

def main(base_path=None, root_molecules=None):
    """
    Main function to process multiple root molecules in a single combined graph.
    
    Args:
        base_path (str): Base directory path
        root_molecules (list): List of dictionaries containing root molecule data
    """
    # Use provided base path or default to current directory
    if base_path is None:
        base_path = os.getcwd()
    
    base_path = Path(base_path)
    print(f"Using base path: {base_path}")
    
    # Create directories
    assets_dir = base_path / "assets"
    assets_dir.mkdir(exist_ok=True)
    
    graphs_dir = base_path / "graphs"
    graphs_dir.mkdir(exist_ok=True)
    
    logs_dir = base_path / "logs"
    logs_dir.mkdir(exist_ok=True)
    
    # Create a timestamped log file
    timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")
    log_file = logs_dir / f"pathway_creation_{timestamp}.log"
    
    # Default root molecules if none provided
    if root_molecules is None:
        root_molecules = [
            {
                "name": "default",
                "root_file": "parent.pickle",
                "iteration_files": [
                    "iteration1_products.pickle",
                    "iteration2_products.pickle",
                    "iteration3_products.pickle"
                ]
            }
        ]
    
    # Check if all required pickle files exist before proceeding
    all_pickle_files = []
    for mol_data in root_molecules:
        all_pickle_files.append(base_path / mol_data["root_file"])
        for iter_file in mol_data["iteration_files"]:
            all_pickle_files.append(base_path / iter_file)
    
    missing_files = [f for f in all_pickle_files if not f.exists()]
    if missing_files:
        print(f"ERROR: The following required pickle files are missing:")
        for f in missing_files:
            print(f"  - {f}")
        print("\nPlease ensure these files exist in the specified base path.")
        return
    
    # Log to console and file
    print(f"Found all required pickle files. Starting combined processing...")
    
    with open(log_file, 'w') as log:
        original_stdout = sys.stdout
        original_stderr = sys.stderr
        
        try:
            sys.stdout = log
            sys.stderr = log
            
            print(f"=== Combined Pathway Creation Log - {timestamp} ===\n")
            
            # Initialize empty lists to collect all molecules
            all_root_molecules = []
            all_iteration_files = []
            
            # Combine all molecules from different root files
            for mol_data in root_molecules:
                print(f"Loading root molecule: {mol_data['name']}")
                
                # Load molecules from this root file
                root_file = str(base_path / mol_data["root_file"])
                root_mols = load_molecules_from_pickle(root_file)
                
                # Add source info to each molecule
                for mol in root_mols:
                    mol.source_name = mol_data["name"]
                
                # Add to combined list
                all_root_molecules.extend(root_mols)
                
                # Load iteration files for this root
                for iter_file in mol_data["iteration_files"]:
                    all_iteration_files.append(str(base_path / iter_file))
            
            # Save combined root molecules to a temporary pickle file
            combined_root_file = base_path / "temp_combined_root.pickle"
            with open(combined_root_file, 'wb') as f:
                for root in all_root_molecules:
                    pickle.dump(root, f)
            
            print(f"Combined {len(all_root_molecules)} root molecules from {len(root_molecules)} sources")
            print(f"Using {len(all_iteration_files)} iteration files for combined processing")
            
            # Process all molecules together
            ordered_pathways, smile_pathways, all_parent_connections = process_iterations(
                str(combined_root_file), all_iteration_files
            )
            
            # Create CSV files with combined data
            compounds_struct = assets_dir / "compounds_struct_combined.csv"
            reactions_struct = assets_dir / "reactions_struct_combined.csv"
            compounds_molForm = assets_dir / "compounds_molForm_combined.csv"
            reactions_molForm = assets_dir / "reactions_molForm_combined.csv"
            
            # Create CSV files
            smile_to_idx = create_compounds_csv(
                ordered_pathways, smile_pathways, 
                output_file=str(compounds_struct), key='Struct'
            )
            create_reactions_csv(
                ordered_pathways, smile_to_idx, all_parent_connections, 
                output_file=str(reactions_struct), key='Struct'
            )
            
            smile_to_idx_2 = create_compounds_csv(
                ordered_pathways, smile_pathways, 
                output_file=str(compounds_molForm), key='MolForm'
            )  
            create_reactions_csv(
                ordered_pathways, smile_to_idx_2, all_parent_connections, 
                output_file=str(reactions_molForm), key='MolForm'
            )

            # Visualize combined network
            output_prefix = str(graphs_dir / "Graph_Combined")
            visualize(
                str(compounds_molForm), str(reactions_molForm), 
                keywords='MolForm', output_prefix=output_prefix
            )
            visualize(
                str(compounds_struct), str(reactions_struct), 
                keywords='MolStruc', output_prefix=output_prefix
            )
            
            # Clean up temporary file
            if combined_root_file.exists():
                os.remove(combined_root_file)
                
            print("\nFiles created for combined visualization:")
            print(f"1. {compounds_struct} - Combined structure-based compounds file")
            print(f"2. {reactions_struct} - Combined structure-based reactions file")
            print(f"3. {compounds_molForm} - Combined formula-based compounds file")
            print(f"4. {reactions_molForm} - Combined formula-based reactions file")
            
            print("\nCombined visualizations created:")
            print(f"1. {output_prefix}_molForm.png - Combined molecular formula visualization")
            print(f"2. {output_prefix}_MolStruct.png - Combined molecular structure visualization")
            
        finally:
            sys.stdout = original_stdout
            sys.stderr = original_stderr
            
    print(f"Combined process completed. Full log saved to: {log_file}")

if __name__ == '__main__':
    # import argparse
    
    # parser = argparse.ArgumentParser(description='Create reaction network visualizations from pickle files.')
    # parser.add_argument('--base-path', type=str, default=None, 
    #                     help='Base path for all output directories (default: current directory)')
    
    # args = parser.parse_args()
    
    # Define multiple root molecules to process
    products_dir1 = '/home/paraspb/Atmospheric/Alkane_Oxidation_Process/Automated_Data/Graph_analysis/Pentanes/Products/n-PentaneProd/'
    products_dir2='/home/paraspb/Atmospheric/Alkane_Oxidation_Process/Automated_Data/Graph_analysis/Pentanes/Products/iso-PentaneProd/'
    root_molecules = [
        {
            "name": "n-pentane",
            "root_file": f"{products_dir1}/parent.pickle",
            "iteration_files": [
                f"{products_dir1}iteration1_products.pickle",
                f"{products_dir1}iteration2_products.pickle",
                f"{products_dir1}iteration3_products.pickle"
            ]
        },
        {
            "name": "isopentane",
            "root_file": f"{products_dir2}parent.pickle",
            "iteration_files": [
                f"{products_dir2}iteration1_products.pickle",
                f"{products_dir2}iteration2_products.pickle",
                f"{products_dir2}iteration3_products.pickle"
            ]
        }
    ]
    
    # Use the parsed argument and root molecules list
    main(base_path='/home/paraspb/Atmospheric/Atmospheric-Reactions/codes/Visualization/MultipleMol/', 
         root_molecules=root_molecules)