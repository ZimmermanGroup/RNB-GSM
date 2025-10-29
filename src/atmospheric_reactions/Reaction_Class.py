import os
from pathlib import Path
from atmospheric_reactions import GLOBAL_VAR
from atmospheric_reactions.PlaceReacts_1 import place_molecules, place_molecules_vec, place_molecules_rad
from atmospheric_reactions.findNeighbour import getFirstNeighbour, getAllNeighbour
from atmospheric_reactions.optimizeStructure import constrained_opt_angle,constrained_opt_bond
from atmospheric_reactions.prepareReactant import prepareProducts
from atmospheric_reactions.removeOneH import removeOneH
from atmospheric_reactions.gsm import stk_se_gsm
from atmospheric_reactions.gsmDE import stk_se_de_gsm
from atmospheric_reactions.MoleculeClass import Molecule
from atmospheric_reactions.utils import rdkit_mol_to_stk_mol
from rdkit import Chem
from rdkit.Chem import AllChem
from xtb.ase import calculator
from ase.calculators.qchem import QChem

class Reaction:
    def __init__(self,reaction,molecule,index) -> None:
        self.molecule=molecule
        self.indexToAttack=index
        self.reaction_type=reaction
        
        if self.reaction_type==GLOBAL_VAR.REACTION_1:
            self.mol1=self.molecule
            self.distance=GLOBAL_VAR.DISTANCE_1
            self.mol2=GLOBAL_VAR.CLORINE
            self.index2=0
            self.multiplicity=GLOBAL_VAR.DOUBLET
       
        elif self.reaction_type==GLOBAL_VAR.REACTION_2:
            self.mol1=removeOneH(molecule=self.molecule,index=self.indexToAttack)
            self.distance=GLOBAL_VAR.DISTANCE_2
            self.mol2=GLOBAL_VAR.O2
            self.index2=1
            self.multiplicity=GLOBAL_VAR.DOUBLET
            self.offset=[-0.24358,0.54583,-2.3985]
        
        elif self.reaction_type==GLOBAL_VAR.REACTION_3a:
            self.mol1=prepareProducts(initialMol=self.molecule,fragmentMol=GLOBAL_VAR.O2_rad,atom_index=self.indexToAttack)
            self.distance=GLOBAL_VAR.DISTANCE_3a
            self.mol2=GLOBAL_VAR.NO
            self.index2=1
            self.multiplicity=GLOBAL_VAR.TRIPLET
            self.offset=[0.83,1.12,-1.47]
            mol=Molecule(self.mol1)
            self.indexToAttack=mol.find_attack_sites()
        
        elif self.reaction_type==GLOBAL_VAR.REACTION_3b:
            self.mol0=prepareProducts(initialMol=self.molecule,fragmentMol=GLOBAL_VAR.O2_rad,atom_index=self.indexToAttack)
            mol=Molecule(self.mol0)
            self.indexToAttack=mol.find_attack_sites()
            self.mol1=prepareProducts(initialMol=self.mol0,fragmentMol=GLOBAL_VAR.no,atom_index=self.indexToAttack)
            self.distance=GLOBAL_VAR.DISTANCE_3b
            self.mol2=GLOBAL_VAR.NO
            self.index2=1
            self.multiplicity=GLOBAL_VAR.SINGLET
        
        elif self.reaction_type==GLOBAL_VAR.REACTION_3c:
            self.mol1=prepareProducts(initialMol=self.molecule,fragmentMol=GLOBAL_VAR.O2_rad,atom_index=self.indexToAttack)
            self.distance=GLOBAL_VAR.DISTANCE_3c
            self.mol2=GLOBAL_VAR.HO2
            self.index2=2
            self.multiplicity=GLOBAL_VAR.SINGLET
            self.offset=[]
            # self.indexToAttack=self.mol1.find_attack_sites()
        
        elif self.reaction_type==GLOBAL_VAR.REACTION_4a:
            self.mol1=prepareProducts(initialMol=self.molecule,fragmentMol=GLOBAL_VAR.O,atom_index=self.indexToAttack)
            self.distance=GLOBAL_VAR.DISTANCE_4a
            self.mol2=GLOBAL_VAR.O2
            self.index2=1
            self.multiplicity=GLOBAL_VAR.DOUBLET
            self.offset=[]
            # self.indexToAttack=self.mol1.find_attack_sites()
        
        elif self.reaction_type==GLOBAL_VAR.REACTION_4b:
            self.mol1=prepareProducts(initialMol=self.molecule,fragmentMol=GLOBAL_VAR.O,atom_index=self.indexToAttack)
            self.multiplicity=GLOBAL_VAR.DOUBLET
            self.mol2=GLOBAL_VAR.O2
            self.offset=[]
        
    def perform(self):

        # mol1=Chem.AddHs(self.molecule)
        path=Path.cwd()
        nt=8

        AllChem.EmbedMolecule(self.mol1, AllChem.ETKDG())
        AllChem.EmbedMolecule(self.mol2, AllChem.ETKDG())

        if self.reaction_type==GLOBAL_VAR.REACTION_1:

            complex,attack_index=place_molecules_vec(mol1=self.mol1,index1=self.indexToAttack,
                                    mol2=self.mol2,index2=self.index2,distance=self.distance,neighbor='H')
            
        elif self.reaction_type==GLOBAL_VAR.REACTION_4a:
            complex,attack_index=place_molecules_vec(mol1=self.mol1,index1=self.indexToAttack,
                                    mol2=self.mol2,index2=self.index2,distance=self.distance,neighbor='H')
        elif self.reaction_type==GLOBAL_VAR.REACTION_2:
            complex=place_molecules_rad(mol1=self.mol1,index1=self.indexToAttack,
                                    mol2=self.mol2,index2=self.index2,distance=self.distance)

        # else:
        #     complex=place_molecules(mol1=self.mol1,index1=self.indexToAttack,
        #                             mol2=self.mol2,index2=self.index2,distance=self.distance,offset=self.offset)
           

        
        ##index for contrained optimization
        atm_idx1=self.indexToAttack
        atm_idx2=self.mol1.GetNumAtoms()+1

        if self.reaction_type==GLOBAL_VAR.REACTION_3b:
            atm_idx2=self.mol0.GetNumAtoms()+1
            atm_idx3=self.mol0.GetNumAtoms()
            complex_opt=constrained_opt_angle(molecule=self.mol1,atm_ind1=atm_idx1,
                                              atm_ind2=atm_idx2,atm_ind3=atm_idx3,
                                              angle=102,multiplicity=1)
        # else:
        #     complex_opt=constrained_opt_bond(molecule=complex,atm_ind1=atm_idx1,
        #                                          atm_ind2=atm_idx2,distance=self.distance,multiplicity=self.multiplicity)
            #complex_opt=rdkit_mol_to_stk_mol(complex)
        
        if self.reaction_type==GLOBAL_VAR.REACTION_1:
            atm1= attack_index #hydrogen attached to C
            atm2= atm_idx2-1 ##clorine
            atm3=atm_idx1 ##carbon
            driving_coordinates = [("ADD", atm1+1,atm2+1), ("BREAK",atm1+1,atm3+1)]

            complex_opt=constrained_opt_bond(molecule=complex,atm_ind1=attack_index,
                                                 atm_ind2=atm2,distance=self.distance,multiplicity=self.multiplicity)

            stk_se_gsm(stk_mol=complex_opt,multiplicity=self.multiplicity,driving_coordinates=driving_coordinates,rtype=2,
                    # ase_calculator=calculator.XTB(method='GFN2-xTB', uhf=(1)
                       ase_calculator=QChem(
                        method="B3LYP",
                        basis="6-31G*",
                        multiplicity=self.multiplicity,
                        nt=nt,
                        max_scf_cycles='1000',
                        SCF_CONVERGENCE='6',
                        SCF_ALGORITHM='RCA_DIIS',
                        UNRESTRICTED='TRUE'
                       ))
        
        elif self.reaction_type==GLOBAL_VAR.REACTION_2:
            atm1=atm_idx1 #C radical
            atm2=atm_idx2 ##Oxygen
            driving_coordinates = [("ADD",atm1+1,atm2+1)]

            complex_opt=constrained_opt_bond(molecule=complex,atm_ind1=atm1,
                                                 atm_ind2=atm2,distance=self.distance,multiplicity=self.multiplicity)

            stk_se_gsm(stk_mol=complex_opt,multiplicity=self.multiplicity,driving_coordinates=driving_coordinates,rtype=0,
                        # ase_calculator=calculator.XTB(method='GFN2-xTB', uhf=(1)),
                        ase_calculator=QChem(
                        method="B3LYP",
                        basis="6-31G*",
                        multiplicity=self.multiplicity,
                        nt=nt,
                        max_scf_cycles='1000',
                        SCF_CONVERGENCE='6',
                        SCF_ALGORITHM='DIIS',
                        UNRESTRICTED='TRUE',
                        INTERNAL_STABILITY='TRUE',
                        INTERNAL_STABILITY_ITER='8'
                       ))
        
        elif self.reaction_type==GLOBAL_VAR.REACTION_3a:
            atm1=atm_idx1 #oxygen
            atm2=atm_idx2 #nitrogen fro NO
            atm3=getFirstNeighbour(mol=self.mol1,index=atm1,target_atom='O')##neigbour oxygen
            driving_coordinates = [("ADD",atm1+1,atm2+1 ), ("BREAK",atm1+1,atm3+1)]

            complex=place_molecules(mol1=self.mol1,index1=self.indexToAttack,
                                    mol2=self.mol2,index2=self.index2,distance=self.distance,offset=self.offset)
           


            complex_opt=constrained_opt_bond(molecule=complex,atm_ind1=atm1,
                                                 atm_ind2=atm2,distance=self.distance,multiplicity=self.multiplicity)
            
            stk_se_gsm(stk_mol=complex_opt,multiplicity=self.multiplicity,driving_coordinates=driving_coordinates,rtype=2,
                    # ase_calculator=calculator.XTB(method='GFN2-xTB', uhf=(2)))
                        ase_calculator=QChem(
                        method="B3LYP",
                        basis="6-31G*",
                        multiplicity=self.multiplicity,
                        nt=nt,
                        max_scf_cycles='1000',
                        SCF_CONVERGENCE='6',
                        SCF_ALGORITHM='RCA_DIIS',
                        UNRESTRICTED='TRUE',
                        # INTERNAL_STABILITY='TRUE',
                        # INTERNAL_STABILITY_ITER='4'
                        ))
                       
        
        elif self.reaction_type==GLOBAL_VAR.REACTION_3b:
            atm1=atm_idx1 #oxygen
            atm2=atm_idx2-1 #nitrogen fro NO
            atm3=getFirstNeighbour(mol=self.mol1,index=atm1,target_atom='O')##neigbour oxygen
            driving_coordinates = [("ADD",atm2+1,atm3+1 ), ("BREAK",atm1+1,atm3+1)]
            
            stk_se_gsm(stk_mol=complex_opt,multiplicity=self.multiplicity,driving_coordinates=driving_coordinates,rtype=2,
                    #    ase_calculator=calculator.XTB(method='GFN2-xTB', uhf=(2)),
                        ase_calculator=QChem(
                        method="B3LYP",
                        basis="6-31G*",
                        multiplicity=self.multiplicity,
                        nt=nt,
                        max_scf_cycles='1000',
                        SCF_CONVERGENCE='6',
                        SCF_ALGORITHM='DIIS',
                        UNRESTRICTED='TRUE',
                        INTERNAL_STABILITY='TRUE',
                        INTERNAL_STABILITY_ITER='8'))
        
        elif self.reaction_type==GLOBAL_VAR.REACTION_3c:
            atm1=atm_idx1 #oxygen
            atm2=atm_idx2 #hydrogen from OOH
            atm3=getFirstNeighbour(mol=self.molecule,index=atm2,target_atom='O') #O attached to H
            driving_coordinates = [("ADD",atm1+1,atm2+1 ), ("BREAK",atm2+1,atm3+1)]

            complex=place_molecules(mol1=self.mol1,index1=self.indexToAttack,
                                    mol2=self.mol2,index2=self.index2,distance=self.distance,offset=self.offset)
           


            stk_se_gsm(complex_opt,multiplicity=self.multiplicity,driving_coordinates=driving_coordinates,ase_calculator=calculator.XTB())
        
        elif self.reaction_type==GLOBAL_VAR.REACTION_4a:
            atm1= attack_index # hydrogen #getFirstNeighbour(mol=self.molecule,index=indexToAttack,target_atom='H') ##hydrogen attached to indextoAttack
            atm2=atm_idx2 #oxygen
            atm3=atm_idx1 #carbon
            driving_coordinates = [("ADD",atm1+1,atm2+1 ), ("BREAK",atm1+1,atm3+1 )]
            #print(f"{atm1},{atm2}")

            complex_opt=constrained_opt_bond(molecule=complex,atm_ind1=attack_index,
                                                atm_ind2=atm_idx2,distance=self.distance,multiplicity=self.multiplicity)
            
            stk_se_gsm(stk_mol=complex_opt,multiplicity=self.multiplicity,driving_coordinates=driving_coordinates,rtype=2,
                    # ase_calculator=calculator.XTB(method='GFN2-xTB', uhf=(1),max_iterations=500),
                    ase_calculator=QChem(
                        method="B3LYP",
                        basis="6-31G*",
                        multiplicity=self.multiplicity,
                        nt=nt,
                        max_scf_cycles='1000',
                        SCF_CONVERGENCE='6',
                        SCF_ALGORITHM='DIIS',
                        UNRESTRICTED='TRUE',
                        INTERNAL_STABILITY='TRUE',
                        INTERNAL_STABILITY_ITER='8'
                        ))
        
        elif self.reaction_type==GLOBAL_VAR.REACTION_4b: #has to be 2 of these
            atm1=self.indexToAttack  #getFirstNeighbour(mol=self.molecule,index=atm_idx1,target_atom='C')
            listOfCarbon=getAllNeighbour(mol=self.mol1,index=atm1,target_atom='C')
            mol1=rdkit_mol_to_stk_mol(self.mol1)
            for carbon in listOfCarbon:
                atm2=carbon
                newDir=Path(f'break_idx_{carbon}')
                newDir.mkdir(parents=True,exist_ok=True)
                os.chdir(newDir)

                driving_coordinates = [("BREAK",atm1+1,atm2+1 )]
                stk_se_gsm(stk_mol=mol1,multiplicity=self.multiplicity,driving_coordinates=driving_coordinates,rtype=2,
                           #ase_calculator=calculator.XTB(method='GFN2-xTB', uhf=(1)),
                       ase_calculator=QChem(
                        method="B3LYP",
                        basis="6-31G*",
                        multiplicity=self.multiplicity,
                        nt=nt,
                        max_scf_cycles='1000',
                        SCF_CONVERGENCE='6',
                        SCF_ALGORITHM='RCA_DIIS',
                        UNRESTRICTED='TRUE',
                        ))
                os.chdir("../")
            
            # atm3=listOfCarbon[0]
            # atm4=listOfCarbon[1]
            # driving_coordinates1 = [("BREAK",atm1,atm3 )]
            # driving_coordinates2 = [("BREAK",atm1,atm3 )]
        
        # elif self.reaction_type==GLOBAL_VAR.REACTION_4c:
        #     atm1=
        #     atm2=
        #     atm3=
        #     atm4=
        #     driving_coordinates = [("ADD", ), ("BREAK", )]
        
        
        
        

