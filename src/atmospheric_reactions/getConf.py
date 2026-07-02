import subprocess
import shutil
import os
from rdkit import Chem
from atmospheric_reactions import GLOBAL_VAR
from rdkit.Chem.rdmolfiles import MolToXYZBlock
from atmospheric_reactions.utils import load_stk_mol_list
from atmospheric_reactions.optimizeStructure import generalOptXTB
from atmospheric_reactions.PlaceReacts import place_molecules_vec,place_molecules_rad,place_molecules,place_molecules_vec_dih
from atmospheric_reactions.prepareReactant import prepareProducts
from atmospheric_reactions.MoleculeClass import Molecule
import numpy as np
from rdkit.Chem import AllChem
from pathlib import Path
from rdkit.Chem import Draw


def find_crest_executable():
    """Find the full path to crest executable"""
    # First try shutil.which()
    crest_path = shutil.which("crest")
    if crest_path:
        return crest_path
    
    # If not found, try common conda environment paths
    conda_prefix = os.environ.get('CONDA_PREFIX')
    if conda_prefix:
        potential_path = os.path.join(conda_prefix, 'bin', 'crest')
        if os.path.exists(potential_path):
            return potential_path
    
    # Try to find in PATH manually
    for path in os.environ.get("PATH", "").split(":"):
        potential_path = os.path.join(path, "crest")
        if os.path.exists(potential_path):
            return potential_path
    
    raise FileNotFoundError("crest executable not found. Make sure it's installed and your conda environment is activated.")

def getConf(mol, multiplicity, indexToAttack, reactionType, distance, index2, mol2):
    newDir = Path('conf')
    newDir.mkdir(parents=True, exist_ok=True)
    os.chdir(newDir)

    inConf = generalOptXTB(mol, multiplicity)
    
    with open("optStruc.xyz", "w") as file:
        file.write(MolToXYZBlock(inConf))
    file.close()

    # Use the specific conda environment path
    conda_env_path = "/home/paraspb/Atmospheric/Atmospheric-Reactions/.conda"
    crest_path = os.path.join(conda_env_path, "bin", "crest")
    
    # Check if crest exists in the specified path
    # if not os.path.exists(crest_path):
    #     raise FileNotFoundError(f"crest executable not found at {crest_path}")
    
    print(f"Using crest from: {crest_path}")
    
    # Use the full path to crest
    command = [crest_path, "optStruc.xyz", "--gfn2", "-T", "8", "-ewin", "5", "--noreftopo"]
    
    # result = subprocess.run(command, stdout=subprocess.PIPE, stderr=subprocess.PIPE)

    # if result.returncode == 0:
    #     print("CREST ran successfully!")
    #     print(result.stdout.decode())
    # else:
    #     print("CREST encountered an error.")
    #     print(result.stderr.decode())

    dir = Path.cwd()
    # file = os.path.join(dir, "crest_conformers.xyz")
    file = os.path.join(dir, "optStruc.xyz")
    
    # Read energies file if available
    energies = []
    try:
        with open(os.path.join(dir, "crest_conformers.energies"), "r") as f:
            for line in f:
                if line.strip():
                    parts = line.strip().split()
                    if len(parts) >= 2:
                        try:
                            energies.append(float(parts[1]))
                        except ValueError:
                            pass
    except FileNotFoundError:
        pass
    
    string = load_stk_mol_list(file)
    conformers = []
    finalConformers = []
    allComplex = []
    confDictlist = []
    
    # Load conformers - sort by energy if available
    if energies and len(energies) == len(string):
        # Create (energy, mol) pairs and sort by energy
        pairs = [(e, m) for e, m in zip(energies, string)]
        pairs.sort(key=lambda x: x[0])  # Sort by energy
        
        # Extract sorted mols
        for _, mol in pairs:
            conformers.append(mol.to_rdkit_mol())
    else:
        # No energy data, use as-is
        for mol in string:
            conformers.append(mol.to_rdkit_mol())
    
    for conf in conformers:
        conformer = conf.GetConformer()
        numAtoms = conformer.GetNumAtoms()
        neighbors = []

        # Handle different reaction types
        if reactionType == GLOBAL_VAR.REACTION_1:
            complex, indexOfAttack = place_molecules_vec(mol1=conf, index1=indexToAttack,
                                    mol2=mol2, index2=index2, distance=distance, neighbor='H')
            attack_index = conf.GetNumAtoms()
        if reactionType == GLOBAL_VAR.REACTION_2:
            complex = place_molecules_rad(mol1=conf, index1=indexToAttack,
                                    mol2=mol2, index2=index2, distance=distance)
            attack_index = conf.GetNumAtoms() + 1
            indexOfAttack = indexToAttack
        if reactionType == GLOBAL_VAR.REACTION_3a:
            complex = place_molecules(mol1=conf, index1=indexToAttack,
                                    mol2=mol2, index2=index2, distance=distance, offset=[0.83, 1.12, -1.47])
            attack_index = conf.GetNumAtoms() + 1
            indexOfAttack = indexToAttack
        if reactionType == GLOBAL_VAR.REACTION_4a:
            complex, indexOfAttack = place_molecules_vec_dih(mol1=conf, index1=indexToAttack,
                                    mol2=mol2, index2=index2, distance=distance, neighbor='H')
            attack_index = conf.GetNumAtoms() + 1
        
        # Store in dictionary and add to lists
        dict = {'conf': complex, 'indexOfAttack': indexOfAttack}
        confDictlist.append(dict)
        finalConformers.append(complex)
        allComplex.append(complex)

        # Check for clashes
        complexConf = complex.GetConformer()
        attackingAtom = complex.GetAtomWithIdx(attack_index)
        attackingAtomPos = complexConf.GetAtomPosition(attack_index)
        
        # Build neighbors list
        for neighbor1 in attackingAtom.GetNeighbors():
            nbr1Idx = neighbor1.GetIdx()
            neighbors.append(nbr1Idx)
        for neighborH in complex.GetAtomWithIdx(indexToAttack).GetNeighbors():
            if complex.GetAtomWithIdx(neighborH.GetIdx()).GetAtomicNum() == 1:
                neighbors.append(neighborH.GetIdx())
        neighbors.append(attack_index)
        neighbors.append(indexOfAttack)
        print(neighbors)

        # Check for clashes
        clash_detected = False
        for atom in complex.GetAtoms():
            atom_index = atom.GetIdx()
            if atom_index not in neighbors:
                dist = np.linalg.norm(np.array([attackingAtomPos.x, attackingAtomPos.y, attackingAtomPos.z]) - 
                                     np.array([complexConf.GetAtomPosition(atom_index).x,
                                             complexConf.GetAtomPosition(atom_index).y,
                                             complexConf.GetAtomPosition(atom_index).z]))
                cutOff = distance - 0.5
                if dist < cutOff:
                    clash_detected = True
                    break
        
        # If clash detected, remove from lists
        if clash_detected:
            finalConformers.pop()  # Remove the last added conformer
            confDictlist.pop()  # Remove the last added dictionary
            
    print(len(conformers))
    print(len(finalConformers))
    
    with open("eligible_conf.xyz", "w") as file:
        for complex in finalConformers:
            file.write(MolToXYZBlock(complex))
    
    with open("all_conf.xyz", "w") as file:
        for complex in allComplex:
            file.write(MolToXYZBlock(complex))
    
    file.close()
    os.chdir("../")
    
    # Return only if we have valid conformers
    if confDictlist:
        return confDictlist[0]['conf'], confDictlist[0]['indexOfAttack']
    else:
        print("No eligible conformers found!")
        return None, None


def getConf4c(mol, multiplicity, attackIndex, cutOffDis=3.5):
    newDir = Path('conf')
    newDir.mkdir(parents=True, exist_ok=True)
    os.chdir(newDir)

    inConf = generalOptXTB(mol, multiplicity)
    
    with open("optStruc.xyz", "w") as file:
        file.write(MolToXYZBlock(inConf))

    # Use the specific conda environment path
    conda_env_path = "/home/paraspb/Atmospheric/Atmospheric-Reactions/.conda"
    crest_path = os.path.join(conda_env_path, "bin", "crest")
    
    # Check if crest exists in the specified path
    if not os.path.exists(crest_path):
        raise FileNotFoundError(f"crest executable not found at {crest_path}")
    
    print(f"Using crest from: {crest_path}")

    command = [crest_path, "optStruc.xyz", "--gfn2", "-T", "8", "-ewin", "5"]
    # result = subprocess.run(command, stdout=subprocess.PIPE, stderr=subprocess.PIPE)

    # if result.returncode == 0:
    #     print("CREST ran successfully!")
    # else:
    #     print("CREST encountered an error.")
    #     print(result.stderr.decode())

    dir = Path.cwd()
    # file = os.path.join(dir, "crest_conformers.xyz")
    file = os.path.join(dir, "optStruc.xyz")
    
    # Read energies file if available
    energies = []
    try:
        with open(os.path.join(dir, "crest_conformers.energies"), "r") as f:
            for line in f:
                if line.strip():
                    parts = line.strip().split()
                    if len(parts) >= 2:
                        try:
                            energies.append(float(parts[1]))
                        except ValueError:
                            pass
    except FileNotFoundError:
        pass

    string = load_stk_mol_list(file)
    conformers = []
    conformer_h_dict = []  # List of dictionaries to track conformer and H index
    
    # # Load conformers - sort by energy if available
    # if energies and len(energies) == len(string):
    #     # Create (energy, mol) pairs and sort by energy
    #     pairs = [(e, m) for e, m in zip(energies, string)]
    #     pairs.sort(key=lambda x: x[0])  # Sort by energy
        
    #     # Extract sorted mols
    #     for _, mol in pairs:
    #         conformers.append(mol.to_rdkit_mol())
    # else:
    #     # No energy data, use as-is
    for mol in string:
        conformers.append(mol.to_rdkit_mol())
    
    for conf in conformers:
        conformer = conf.GetConformer()
        numAtoms = conformer.GetNumAtoms()
        attackAtomPos = conformer.GetAtomPosition(attackIndex)
        eligibleH = []

        # Find hydrogen atoms within 5 bonds
        attackAtom = conf.GetAtomWithIdx(attackIndex)
        for neighbor1 in attackAtom.GetNeighbors():
            nbr1Idx = neighbor1.GetIdx()
            if conf.GetAtomWithIdx(nbr1Idx).GetAtomicNum() != 1:
                for neighbor2 in conf.GetAtomWithIdx(nbr1Idx).GetNeighbors():
                    nbr2Idx = neighbor2.GetIdx()
                    if conf.GetAtomWithIdx(nbr2Idx).GetAtomicNum() != 1 and nbr2Idx != attackIndex:
                        for neighbor3 in conf.GetAtomWithIdx(nbr2Idx).GetNeighbors():
                            nbr3Idx = neighbor3.GetIdx()
                            if conf.GetAtomWithIdx(nbr3Idx).GetAtomicNum() != 1 and nbr3Idx != nbr1Idx:
                                for neighbor4 in conf.GetAtomWithIdx(nbr3Idx).GetNeighbors():
                                    nbr4Idx = neighbor4.GetIdx()
                                    if conf.GetAtomWithIdx(nbr4Idx).GetAtomicNum() != 1 and nbr4Idx != nbr2Idx:
                                        for neighbor5 in conf.GetAtomWithIdx(nbr4Idx).GetNeighbors():
                                            nbr5Idx = neighbor5.GetIdx()
                                            if conf.GetAtomWithIdx(nbr5Idx).GetAtomicNum() == 1 and nbr5Idx != nbr4Idx:
                                                eligibleH.append(nbr5Idx)
                                          
        print(eligibleH)
        
        # Check for H atoms within cutoff distance
        for Hidx in eligibleH:
            distance = np.linalg.norm(np.array([attackAtomPos.x, attackAtomPos.y, attackAtomPos.z]) - 
                                     np.array([conformer.GetAtomPosition(Hidx).x,
                                             conformer.GetAtomPosition(Hidx).y,
                                             conformer.GetAtomPosition(Hidx).z]))
            if distance < cutOffDis:
                # Store the conformer and its H index in a dictionary
                conf_dict = {'conf': conf, 'h_index': Hidx}
                conformer_h_dict.append(conf_dict)
                break
                
    print(len(conformers))
    print(len(conformer_h_dict))
    
    # Write eligible conformers to XYZ file
    with open("eligible_Conformers.xyz", "w") as file:
        for conf_dict in conformer_h_dict:
            file.write(MolToXYZBlock(conf_dict['conf']))
    file.close()
    
    os.chdir("../")

    if conformer_h_dict:
        # Return the first eligible conformer and its H index
        return conformer_h_dict[0]['conf'], conformer_h_dict[0]['h_index']
    else:
        return -1

if __name__ == "__main__":
    cutoff=2.1
    cutoff4a=3.5
    index=4

    
    distance=GLOBAL_VAR.DISTANCE_3a
    mol2=GLOBAL_VAR.NO
    index2=1
    multiplicity=2
    AllChem.EmbedMolecule(mol2, AllChem.ETKDG())

    # molecule=load_stk_mol_list("opt_bond.xyz")
    # alkane=molecule[0].to_rdkit_mol 
    alkane=Chem.AddHs(Chem.MolFromSmiles("C(C)CCC"))
    mol0=prepareProducts(initialMol=alkane,fragmentMol=GLOBAL_VAR.O2_rad,atom_index=1)
    AllChem.EmbedMolecule(mol0, AllChem.ETKDG())
    mol=Molecule(mol0)
    molec=mol.molecule
    AllChem.EmbedMolecule(molec, AllChem.ETKDG())
    indexToAttack=mol.find_attack_sites()[0]



    os.chdir("/home/paraspb/Atmospheric/Atmospheric-Reactions/codes/conformerSampling/")

    mol,atInd=getConf(mol=molec,multiplicity=multiplicity,indexToAttack=indexToAttack,reactionType=GLOBAL_VAR.REACTION_3a,distance=distance,index2=index2,mol2=mol2)
    print(atInd)
    img = Draw.MolToImage(mol)
    img.show()