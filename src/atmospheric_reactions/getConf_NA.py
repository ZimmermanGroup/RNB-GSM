import subprocess
from rdkit import Chem
import os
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


def getConf(mol,multiplicity,indexToAttack,reactionType,distance,index2,mol2):
    newDir=Path('conf')
    newDir.mkdir(parents=True,exist_ok=True)
    os.chdir(newDir)

    inConf=generalOptXTB(mol,multiplicity)
    
    with open("optStruc.xyz", "w") as file:
        file.write(MolToXYZBlock(inConf))
    file.close()

    command = ["crest", "optStruc.xyz", "--gfn2", "-T", "8", "-ewin", "5"]

    # Execute the command
    # result = subprocess.run(command, stdout=subprocess.PIPE, stderr=subprocess.PIPE)

    # # Check the result and handle output or errors
    # if result.returncode == 0:
    #     print("CREST ran successfully!")
    #     print(result.stdout.decode())  # Print standard output
    # else:
    #     print("CREST encountered an error.")
    #     print(result.stderr.decode())

    dir=Path.cwd()
    # file=os.path.join(dir,"crest_conformers.xyz")
    file=os.path.join(dir,"optStruc.xyz")

    string=load_stk_mol_list(file)
    conformers=[]
    finalConformers=[]
    allComplex=[]
    confDictlist=[]
    for mol in string:
        conformers.append(mol.to_rdkit_mol())
    
    for conf in conformers:
        conformer=conf.GetConformer()
        numAtoms=conformer.GetNumAtoms()
        neighbors =[] # { neighbor.GetIdx() for neighbor in conf.GetAtomWithIdx(attackIndex).GetNeighbors() }

        if reactionType==GLOBAL_VAR.REACTION_1:
            complex,indexOfAttack=place_molecules_vec(mol1=conf,index1=indexToAttack,
                                    mol2=mol2,index2=index2,distance=distance,neighbor='H')
            attack_index=conf.GetNumAtoms()
        if reactionType==GLOBAL_VAR.REACTION_2:
            complex=place_molecules_rad(mol1=conf,index1=indexToAttack,
                                    mol2=mol2,index2=index2,distance=distance)
            attack_index=conf.GetNumAtoms()+1
            indexOfAttack=indexToAttack
        if reactionType==GLOBAL_VAR.REACTION_3a:
            complex=place_molecules(mol1=conf,index1=indexToAttack,
                                    mol2=mol2,index2=index2,distance=distance,offset=[0.83,1.12,-1.47])
            attack_index=conf.GetNumAtoms()+1
            indexOfAttack=indexToAttack
        if reactionType==GLOBAL_VAR.REACTION_4a:
            complex,indexOfAttack=place_molecules_vec_dih(mol1=conf,index1=indexToAttack,
                                    mol2=mol2,index2=index2,distance=distance,neighbor='H')
            attack_index=conf.GetNumAtoms()+1

        # attackAtom=conf.GetAtomWithIdx(attackIndex)
        # for neighbor1 in attackAtom.GetNeighbors():
        #     nbr1Idx=neighbor1.GetIdx()
        #     neighbors.append(nbr1Idx)
        #     if attackAtom.GetAtomicNum()!= 6:
        #         for neighbor2 in conf.GetAtomWithIdx(nbr1Idx).GetNeighbors():
        #             neighbors.append(neighbor2.GetIdx())
        
        dict={'conf':complex,'indexOfAttack':indexOfAttack}
        confDictlist.append(dict)
        finalConformers.append(complex)
        allComplex.append(complex)


        complexConf=complex.GetConformer()
        attackingAtom=complex.GetAtomWithIdx(attack_index)
        attackingAtomPos=complexConf.GetAtomPosition(attack_index)
        for neighbor1 in attackingAtom.GetNeighbors():
            nbr1Idx=neighbor1.GetIdx()
            neighbors.append(nbr1Idx)
        for neighborH in complex.GetAtomWithIdx(indexToAttack).GetNeighbors():
            if complex.GetAtomWithIdx(neighborH.GetIdx()).GetAtomicNum()==1:
                neighbors.append(neighborH.GetIdx())
        neighbors.append(attack_index)
        neighbors.append(indexOfAttack)
        print(neighbors)

        for atom in complex.GetAtoms():
            atom_index = atom.GetIdx()
            if atom_index not in neighbors:
                dist=np.linalg.norm(attackingAtomPos-complexConf.GetAtomPosition(atom_index))
                cutOff=distance-0.5
                if dist<cutOff:
                    finalConformers.remove(complex)
                    del confDictlist[-1]
                    # rConf=conf
                    break
            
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
    return confDictlist[0]['conf'], confDictlist[0]['indexOfAttack']


def getConf4c(mol,multiplicity,attackIndex,cutOffDis=3.5):

    newDir=Path('conf')
    newDir.mkdir(parents=True,exist_ok=True)
    os.chdir(newDir)

    inConf=generalOptXTB(mol,multiplicity)
    
    with open("optStruc.xyz", "w") as file:
        file.write(MolToXYZBlock(inConf))

    command = ["crest", "optStruc.xyz", "--gfn2", "-T", "8", "-ewin", "5"]

    # Execute the command
    result = subprocess.run(command, stdout=subprocess.PIPE, stderr=subprocess.PIPE)

    # Check the result and handle output or errors
    if result.returncode == 0:
        print("CREST ran successfully!")
        print(result.stdout.decode())  # Print standard output
    else:
        print("CREST encountered an error.")
        print(result.stderr.decode())

    dir=Path.cwd()
    file=os.path.join(dir,"crest_conformers.xyz")

    string=load_stk_mol_list(file)
    conformers=[]
    finalConformers=[]
    finalH=[]
    for mol in string:
        conformers.append(mol.to_rdkit_mol())
    # finalConformers.extend(conformers)
    
    for conf in conformers:
        conformer=conf.GetConformer()
        numAtoms=conformer.GetNumAtoms()
        attackAtomPos=conformer.GetAtomPosition(attackIndex)
        eligibleH =[] # { neighbor.GetIdx() for neighbor in conf.GetAtomWithIdx(attackIndex).GetNeighbors() }

        attackAtom=conf.GetAtomWithIdx(attackIndex)
        for neighbor1 in attackAtom.GetNeighbors():
            nbr1Idx=neighbor1.GetIdx()
            if conf.GetAtomWithIdx(nbr1Idx).GetAtomicNum()!= 1:
                for neighbor2 in conf.GetAtomWithIdx(nbr1Idx).GetNeighbors():
                    nbr2Idx=neighbor2.GetIdx()
                    if conf.GetAtomWithIdx(nbr2Idx).GetAtomicNum()!= 1 and nbr2Idx!=attackIndex:
                        for neighbor3 in conf.GetAtomWithIdx(nbr2Idx).GetNeighbors():
                            nbr3Idx=neighbor3.GetIdx()
                            if conf.GetAtomWithIdx(nbr3Idx).GetAtomicNum()!= 1 and nbr3Idx!=nbr1Idx:
                                for neighbor4 in conf.GetAtomWithIdx(nbr3Idx).GetNeighbors():
                                    nbr4Idx=neighbor4.GetIdx()
                                    if conf.GetAtomWithIdx(nbr4Idx).GetAtomicNum()!= 1 and nbr4Idx!=nbr2Idx:
                                        for neighbor5 in conf.GetAtomWithIdx(nbr4Idx).GetNeighbors():
                                            nbr5Idx=neighbor5.GetIdx()
                                            if conf.GetAtomWithIdx(nbr5Idx).GetAtomicNum()==1 and nbr5Idx!=nbr4Idx:
                                                eligibleH.append(nbr5Idx)
                                          
            
                                            
        print(eligibleH)
        for Hidx in eligibleH:
            distance=np.linalg.norm(attackAtomPos-conformer.GetAtomPosition(Hidx))
            if distance<cutOffDis:
                finalH.append(Hidx)
                finalConformers.append(conf)
                break


                
    print(len(conformers))
    print(len(finalConformers))
    with open("eligible_Conformers.xyz", "w") as file:
        for complex in finalConformers:
            file.write(MolToXYZBlock(complex))
    file.close()
    os.chdir("../")

    if len(finalConformers)!=0:
        return finalConformers[0], finalH[0]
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

    # mol,atInd=getConf(mol=molec,multiplicity=multiplicity,indexToAttack=indexToAttack,reactionType=GLOBAL_VAR.REACTION_3a,distance=distance,index2=index2,mol2=mol2)
    print(indexToAttack)
    # img = Draw.MolToImage(mol)
    # img.show()