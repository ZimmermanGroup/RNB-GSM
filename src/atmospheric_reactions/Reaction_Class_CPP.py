import os
from pathlib import Path
from atmospheric_reactions import GLOBAL_VAR
from atmospheric_reactions.PlaceReacts import place_molecules, place_molecules_vec, place_molecules_rad, place_molecules_vec_dih
from atmospheric_reactions.findNeighbour import getFirstNeighbour, getAllNeighbour
from atmospheric_reactions.optimizeStructure import constrained_opt_angle,constrained_opt_bond, generalOpt, constrained_opt_dih_BL, generalOptXTB
from atmospheric_reactions.prepareReactant import prepareProducts
from atmospheric_reactions.removeOneH import removeOneH
# from atmospheric_reactions.gsm import stk_se_gsm
# from atmospheric_reactions.gsmDE import stk_se_de_gsm
from atmospheric_reactions.MoleculeClass import Molecule
from atmospheric_reactions.utils import rdkit_mol_to_stk_mol,load_stk_mol_list
from atmospheric_reactions.getConf import getConf, getConf4c    
from rdkit.Chem.rdmolfiles import MolToXYZBlock    
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolTransforms
# from xtb.ase import calculator
from tblite.ase import TBLite
from ase.calculators.qchem import QChem
import subprocess


class Reaction:
    def __init__(self,reaction,molecule,index) -> None:
        self.molecule=molecule
        self.indexToAttack=index
        self.reaction_type=reaction
        
        if self.reaction_type==GLOBAL_VAR.REACTION_1:
            self.mol1=self.molecule
            self.distance=GLOBAL_VAR.DISTANCE_1
            # self.mol2=GLOBAL_VAR.CLORINE
            self.mol2=GLOBAL_VAR.OH
            self.index2=0
            self.multiplicity=GLOBAL_VAR.DOUBLET
       
        elif self.reaction_type==GLOBAL_VAR.REACTION_2:
            atom=self.molecule.GetAtomWithIdx(self.indexToAttack)
            if atom.GetExplicitValence()==4:
                self.mol1=removeOneH(molecule=self.molecule,index=self.indexToAttack)
            else:
                self.mol1=self.molecule
            self.distance=GLOBAL_VAR.DISTANCE_2
            self.mol2=GLOBAL_VAR.O2
            self.index2=1
            self.multiplicity=GLOBAL_VAR.DOUBLET
            self.offset=[-0.24358,0.54583,-2.3985]
        
        elif self.reaction_type==GLOBAL_VAR.REACTION_3a:
            mol0=prepareProducts(initialMol=self.molecule,fragmentMol=GLOBAL_VAR.O2_rad,atom_index=self.indexToAttack)
            self.distance=GLOBAL_VAR.DISTANCE_3a
            self.mol2=GLOBAL_VAR.NO
            self.index2=1
            self.multiplicity=GLOBAL_VAR.TRIPLET
            self.offset=[0.83,1.12,-1.47]
            mol=Molecule(mol0)
            self.mol1=mol.molecule
            self.indexToAttack=mol.find_attack_sites()[0]

        elif self.reaction_type==GLOBAL_VAR.REACTION_3s:
            # mol0=prepareProducts(initialMol=self.molecule,fragmentMol=GLOBAL_VAR.O2_rad,atom_index=self.indexToAttack)
            # self.distance=GLOBAL_VAR.DISTANCE_3s
            # self.mol2=GLOBAL_VAR.NO
            # self.index2=1
            # self.multiplicity=GLOBAL_VAR.SINGLET
            # self.offset=[0.83,1.12,-1.47]
            # mol=Molecule(mol0)
            # self.mol1=mol.molecule
            # self.indexToAttack=mol.find_attack_sites()[0]
            self.mol0=prepareProducts(initialMol=self.molecule,fragmentMol=GLOBAL_VAR.O2_rad,atom_index=self.indexToAttack)
            mol=Molecule(self.mol0)
            self.indexToAttack=mol.find_attack_sites()[0]
            self.mol1=prepareProducts(initialMol=mol.molecule,fragmentMol=GLOBAL_VAR.no,atom_index=self.indexToAttack)
            self.distance=GLOBAL_VAR.DISTANCE_3s
            self.mol2=GLOBAL_VAR.NO
            self.index2=1
            self.multiplicity=GLOBAL_VAR.SINGLET
        
        
        elif self.reaction_type==GLOBAL_VAR.REACTION_3b:
            self.mol0=prepareProducts(initialMol=self.molecule,fragmentMol=GLOBAL_VAR.O2_rad,atom_index=self.indexToAttack)
            mol=Molecule(self.mol0)
            self.indexToAttack=mol.find_attack_sites()[0]
            self.mol1=prepareProducts(initialMol=mol.molecule,fragmentMol=GLOBAL_VAR.no,atom_index=self.indexToAttack)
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
            self.indexToAttack=self.mol1.find_attack_sites()
        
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
        
        elif self.reaction_type==GLOBAL_VAR.REACTION_4c:
            mol0=prepareProducts(initialMol=self.molecule,fragmentMol=GLOBAL_VAR.O,atom_index=self.indexToAttack)
            mol0=Molecule(mol0)
            self.mol1=mol0.molecule
            self.multiplicity=GLOBAL_VAR.DOUBLET
            self.mol2=GLOBAL_VAR.O2
            self.offset=[]
            self.indexToAttack=mol0.find_attack_sites()[0]
        
        
    def perform(self):

        # mol1=Chem.AddHs(self.molecule)
        ssmPath=Path.cwd()

       
        AllChem.EmbedMolecule(self.mol2, AllChem.ETKDG())
        AllChem.EmbedMolecule(self.mol1, AllChem.ETKDG())

        # confMol1=self.mol1.GetConformer()

        
        # molOpt=self.mol1

        
        if self.reaction_type==GLOBAL_VAR.REACTION_1:
            # cutOff=2.5
            # conformer=getConf(self.mol1,self.indexToAttack,cutOff)
            # molOpt=generalOpt(molecule=conformer,multiplicity=1)

            complex,attack_index=getConf(mol=self.mol1,multiplicity=1,indexToAttack=self.indexToAttack,
                                         reactionType=self.reaction_type,distance=self.distance,index2=self.index2,mol2=self.mol2)
            
        elif self.reaction_type==GLOBAL_VAR.REACTION_4a:
            # cutOff=2.1
            # conformer=getConf(self.mol1,self.indexToAttack,cutOff)
            # molOpt=generalOpt(molecule=self.mol1,multiplicity=2)
            complex,attack_index=getConf(mol=self.mol1,multiplicity=2,indexToAttack=self.indexToAttack,
                                         reactionType=self.reaction_type,distance=self.distance,index2=self.index2,mol2=self.mol2)
        
            
        elif self.reaction_type==GLOBAL_VAR.REACTION_2:
            # molOpt=generalOpt(molecule=self.mol1,multiplicity=2)
            complex,indexToAttack=getConf(mol=self.mol1,multiplicity=2,indexToAttack=self.indexToAttack,
                                         reactionType=self.reaction_type,distance=self.distance,index2=self.index2,mol2=self.mol2)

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

            
            

            qstartFileName = "qstart"
            qstartFilePath = os.path.join(ssmPath, qstartFileName)

            with open(qstartFilePath, 'w') as fh:
                fh.writelines("$rem\n")
                fh.writelines("JOBTYPE FORCE\n")
                fh.writelines("EXCHANGE B3LYP\n")
                fh.writelines("BASIS 6-31G**\n")
                fh.writelines("\n")
                fh.writelines("\n")
                fh.writelines("SCF_ALGORITHM RCA_DIIS\n")
                fh.writelines("SCF_MAX_CYCLES 800\n")
                fh.writelines('SCF_CONVERGENCE 6\n')
                fh.writelines("\n")
                fh.writelines("UNRESTRICTED TRUE\n")
                fh.writelines("SYM_IGNORE TRUE\n")
                fh.writelines('SYMMETRY   FALSE\n')
                fh.writelines("\n")
                fh.writelines("XC_GRID 1\n")
                fh.writelines("$end\n")
                fh.writelines("\n")
                fh.writelines("\n")
                fh.writelines("$molecule\n")

                fh.writelines(f"0 {self.multiplicity}\n")

            isomerFileName = "ISOMERS0001"
            isomerFilePath = os.path.join(ssmPath, isomerFileName)

            with open(isomerFilePath, 'w') as fh:
                fh.writelines("\n")
                fh.writelines("NEW\n")
                fh.writelines(f"ADD {atm1+1} {atm2+1}\n")
                fh.writelines(f"BREAK {atm1+1} {atm3+1}")
            
            complex_opt=constrained_opt_bond(molecule=complex,atm_ind1=attack_index,
                                                 atm_ind2=atm2,distance=self.distance,multiplicity=self.multiplicity)
            
            src_file=os.path.join('./', 'opt_bond.xyz')
            dest_file = os.path.join('./scratch', 'initial0001.xyz')
        
            try:
        # Use cp command to copy and rename the file
                subprocess.run(['cp', src_file, dest_file], check=True)
        #   print(f"File {src_file} copied to {dest_file} and renamed to {new_name}")
            except subprocess.CalledProcessError as e:
                print(f"An error occurred while copying: {e}")
            
            # os.environ['QCSCRATCH'] = os.environ['SLURM_LOCAL_SCRATCH']
            subprocess.run(['sbatch', './scratch/slurm.sbatch'])

            # stk_se_de_gsm(path=path,stk_mol=complex_opt,multiplicity=self.multiplicity,driving_coordinates=driving_coordinates,rtype=2,
            #         # ase_calculator=calculator.XTB(method='GFN2-xTB', uhf=(1)
            #            ase_calculator=QChem(
            #             method="B3LYP",
            #             basis="6-31G*",
            #             multiplicity=self.multiplicity,
            #             nt=nt,
            #             max_scf_cycles='1000',
            #             SCF_CONVERGENCE='6',
            #             SCF_ALGORITHM='RCA_DIIS',
            #             UNRESTRICTED='TRUE'
            #            ))
        
        elif self.reaction_type==GLOBAL_VAR.REACTION_2:
            atm1=atm_idx1 #C radical
            atm2=atm_idx2##Oxygen
            driving_coordinates = [("ADD",atm1+1,atm2+1)]

            # complex_opt=constrained_opt_bond(molecule=complex,atm_ind1=atm1,
            #                                      atm_ind2=atm2,distance=self.distance,multiplicity=self.multiplicity)
            
            

            qstartFileName = "qstart"
            qstartFilePath = os.path.join(ssmPath, qstartFileName)

            with open(qstartFilePath, 'w') as fh:
                fh.writelines("$rem\n")
                fh.writelines("JOBTYPE FORCE\n")
                fh.writelines("EXCHANGE B3LYP\n")
                fh.writelines("BASIS 6-31G**\n")
                fh.writelines("\n")
                fh.writelines("\n")
                fh.writelines("SCF_ALGORITHM ADIIS\n")
                fh.writelines("SCF_MAX_CYCLES 800\n")
                fh.writelines('SCF_CONVERGENCE 6\n')
                fh.writelines("\n")
                fh.writelines("UNRESTRICTED TRUE\n")
                fh.writelines("SYM_IGNORE TRUE\n")
                fh.writelines('SYMMETRY   FALSE\n')
                fh.writelines("\n")
                fh.writelines("INTERNAL_STABILITY TRUE\n")
                fh.writelines("INTERNAL_STABILITY_ITER 8\n")
                fh.writelines("\n")
                fh.writelines("XC_GRID 1\n")
                fh.writelines("$end\n")
                fh.writelines("\n")
                fh.writelines("\n")
                fh.writelines("$molecule\n")

                fh.writelines(f"0 {self.multiplicity}\n")

            isomerFileName = "ISOMERS0001"
            isomerFilePath = os.path.join(ssmPath, isomerFileName)

            with open(isomerFilePath, 'w') as fh:
                fh.writelines("\n")
                fh.writelines("NEW\n")
                fh.writelines(f"ADD {atm1+1} {atm2+1}\n")

            
            with open("opt_bond.xyz", "w") as file:
                rdkit_mol = complex
                file.write(MolToXYZBlock(rdkit_mol))
            
            src_file=os.path.join('./', 'opt_bond.xyz')
            dest_file = os.path.join('./scratch', 'initial0001.xyz')
        
            try:
        # Use cp command to copy and rename the file
                subprocess.run(['cp', src_file, dest_file], check=True)
        #   print(f"File {src_file} copied to {dest_file} and renamed to {new_name}")
            except subprocess.CalledProcessError as e:
                print(f"An error occurred while copying: {e}")
            
            inpFile=os.path.join('./','inpfileq_R2')
            destInp=os.path.join('./','inpfileq')
            try:
        # Use cp command to copy and rename the file
                subprocess.run(['cp',"-f", inpFile, destInp], check=True)
        #   print(f"File {src_file} copied to {dest_file} and renamed to {new_name}")
            except subprocess.CalledProcessError as e:
                print(f"An error occurred while copying: {e}")

            subprocess.run(['sbatch', './scratch/slurm.sbatch'])

            # stk_se_de_gsm(path=path,stk_mol=complex_opt,multiplicity=self.multiplicity,driving_coordinates=driving_coordinates,rtype=0,
            #             # ase_calculator=calculator.XTB(method='GFN2-xTB', uhf=(1)),
            #             ase_calculator=QChem(
            #             method="B3LYP",
            #             basis="6-31G*",
            #             multiplicity=self.multiplicity,
            #             nt=nt,
            #             max_scf_cycles='1000',
            #             SCF_CONVERGENCE='6',
            #             SCF_ALGORITHM='DIIS',
            #             UNRESTRICTED='TRUE',
            #             INTERNAL_STABILITY='TRUE',
            #             INTERNAL_STABILITY_ITER='8'
            #            ))
        
        elif self.reaction_type==GLOBAL_VAR.REACTION_3a:
            atm1=atm_idx1 #oxygen
            atm2=atm_idx2 #nitrogen fro NO
            atm3=getFirstNeighbour(mol=self.mol1,index=atm1,target_atom='O')##neigbour oxygen
            driving_coordinates = [("ADD",atm1+1,atm2+1 ), ("BREAK",atm1+1,atm3+1)]

            complex,indexOfAttack=getConf(mol=self.mol1,multiplicity=1,indexToAttack=self.indexToAttack,
                            reactionType=self.reaction_type,distance=self.distance,index2=self.index2,mol2=self.mol2)
           


            
            

            qstartFileName = "qstart"
            qstartFilePath = os.path.join(ssmPath, qstartFileName)

            with open(qstartFilePath, 'w') as fh:
                fh.writelines("$rem\n")
                fh.writelines("JOBTYPE FORCE\n")
                fh.writelines("EXCHANGE B3LYP\n")
                fh.writelines("BASIS 6-31G**\n")
                fh.writelines("\n")
                fh.writelines("\n")
                fh.writelines("SCF_ALGORITHM RCA_DIIS\n")
                fh.writelines("SCF_MAX_CYCLES 800\n")
                fh.writelines('SCF_CONVERGENCE 6\n')
                fh.writelines("\n")
                fh.writelines("UNRESTRICTED TRUE\n")
                fh.writelines("SYM_IGNORE TRUE\n")
                fh.writelines('SYMMETRY   FALSE\n')
                fh.writelines("\n")
                # fh.writelines("INTERNAL_STABILITY TRUE\n")
                # fh.writelines("INTERNAL_STABILITY_ITER 8\n")
                fh.writelines("\n")
                fh.writelines("XC_GRID 1\n")
                fh.writelines("$end\n")
                fh.writelines("\n")
                fh.writelines("\n")
                fh.writelines("$molecule\n")

                fh.writelines(f"0 {self.multiplicity}\n")

            isomerFileName = "ISOMERS0001"
            isomerFilePath = os.path.join(ssmPath, isomerFileName)

            with open(isomerFilePath, 'w') as fh:
                fh.writelines("\n")
                fh.writelines("NEW\n")
                fh.writelines(f"ADD {atm1+1} {atm2+1}\n")
                fh.writelines(f"BREAK {atm1+1} {atm3+1}")
            
            complex_opt=constrained_opt_bond(molecule=complex,atm_ind1=atm1,
                                                 atm_ind2=atm2,distance=self.distance,multiplicity=self.multiplicity)
            
            src_file=os.path.join('./', 'opt_bond.xyz')
            dest_file = os.path.join('./scratch', 'initial0001.xyz')
        
            try:
        # Use cp command to copy and rename the file
                subprocess.run(['cp', src_file, dest_file], check=True)
        #   print(f"File {src_file} copied to {dest_file} and renamed to {new_name}")
            except subprocess.CalledProcessError as e:
                print(f"An error occurred while copying: {e}")
            
            subprocess.run(['sbatch', './scratch/slurm.sbatch'])
            
            # stk_se_de_gsm(path=path,stk_mol=complex_opt,multiplicity=self.multiplicity,driving_coordinates=driving_coordinates,rtype=2,
            #         # ase_calculator=calculator.XTB(method='GFN2-xTB', uhf=(2)))
            #             ase_calculator=QChem(
            #             method="B3LYP",
            #             basis="6-31G*",
            #             multiplicity=self.multiplicity,
            #             nt=nt,
            #             max_scf_cycles='1000',
            #             SCF_CONVERGENCE='6',
            #             SCF_ALGORITHM='RCA_DIIS',
            #             UNRESTRICTED='TRUE',
            #             # INTERNAL_STABILITY='TRUE',
            #             # INTERNAL_STABILITY_ITER='4'
            #             ))
                       
        elif self.reaction_type==GLOBAL_VAR.REACTION_3s:
            atm1=atm_idx1 #oxygen
            # atm2=atm_idx2 #nitrogen fro NO
            atm3=getFirstNeighbour(mol=self.mol1,index=atm1,target_atom='O')##neigbour oxygen
            # driving_coordinates = [("ADD",atm1+1,atm2+1 ), ("BREAK",atm1+1,atm3+1)]

            # complex=place_molecules(mol1=self.mol1,index1=self.indexToAttack,
                                    # mol2=self.mol2,index2=self.index2,distance=self.distance,offset=self.offset)
           


            # complex_opt=constrained_opt_bond(molecule=complex,atm_ind1=atm1,
            #                                      atm_ind2=atm2,distance=self.distance,multiplicity=self.multiplicity)

            newDir=os.path.join(ssmPath,'conf')
            newDir=Path(newDir)
            newDir.mkdir(parents=True,exist_ok=True)
            os.chdir(newDir)

            inConf=generalOptXTB(self.mol1,self.multiplicity)
            
            with open("optStruc.xyz", "w") as file:
                file.write(MolToXYZBlock(inConf))
            file.close()

            conda_env_path = "/home/paraspb/Atmospheric/Atmospheric-Reactions/.conda"
            crest_path = os.path.join(conda_env_path, "bin", "crest")
            
            # Check if crest exists in the specified path
            if not os.path.exists(crest_path):
                raise FileNotFoundError(f"crest executable not found at {crest_path}")
            
            print(f"Using crest from: {crest_path}")


            command = [crest_path, "optStruc.xyz", "--gfn2", "-T", "8", "-ewin", "5"]

            # Execute the command
            # result = subprocess.run(command, stdout=subprocess.PIPE, stderr=subprocess.PIPE)

            # Check the result and handle output or errors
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
            mol=string[0].to_rdkit_mol()
            AllChem.EmbedMolecule(mol, AllChem.ETKDG())
            os.chdir('../')

            qstartFileName = "qstart"
            qstartFilePath = os.path.join(ssmPath, qstartFileName)

            with open(qstartFilePath, 'w') as fh:
                fh.writelines("$rem\n")
                fh.writelines("JOBTYPE FORCE\n")
                fh.writelines("EXCHANGE B3LYP\n")
                fh.writelines("BASIS 6-31G**\n")
                fh.writelines("\n")
                fh.writelines("\n")
                fh.writelines("SCF_ALGORITHM ADIIS\n")
                fh.writelines("SCF_MAX_CYCLES 800\n")
                fh.writelines('SCF_CONVERGENCE 6\n')
                fh.writelines("\n")
                fh.writelines("UNRESTRICTED TRUE\n")
                fh.writelines("SYM_IGNORE TRUE\n")
                fh.writelines('SYMMETRY   FALSE\n')
                fh.writelines("\n")
                fh.writelines("INTERNAL_STABILITY TRUE\n")
                fh.writelines("INTERNAL_STABILITY_ITER 8\n")
                fh.writelines("\n")
                fh.writelines("XC_GRID 1\n")
                fh.writelines("$end\n")
                fh.writelines("\n")
                fh.writelines("\n")
                fh.writelines("$molecule\n")

                fh.writelines(f"0 {self.multiplicity}\n")

            isomerFileName = "ISOMERS0001"
            isomerFilePath = os.path.join(ssmPath, isomerFileName)

            with open(isomerFilePath, 'w') as fh:
                fh.writelines("\n")
                fh.writelines("NEW\n")
                # fh.writelines(f"ADD {atm1+1} {atm2+1}\n")
                fh.writelines(f"BREAK {atm1+1} {atm3+1}")

            
            complex_opt=generalOpt(molecule=mol,multiplicity=self.multiplicity)
            src_file=os.path.join('./', 'opt_bond.xyz')
            dest_file = os.path.join('./scratch', 'initial0001.xyz')
        
            try:
        # Use cp command to copy and rename the file
                subprocess.run(['cp', src_file, dest_file], check=True)
        #   print(f"File {src_file} copied to {dest_file} and renamed to {new_name}")
            except subprocess.CalledProcessError as e:
                print(f"An error occurred while copying: {e}")
            
            subprocess.run(['sbatch', './scratch/slurm.sbatch'])


        elif self.reaction_type==GLOBAL_VAR.REACTION_3b:
            atm1=atm_idx1 #oxygen
            atm2=atm_idx2-1 #nitrogen fro NO
            atm3=getFirstNeighbour(mol=self.mol1,index=atm1,target_atom='O')##neigbour oxygen
            driving_coordinates = [("ADD",atm2+1,atm3+1 ), ("BREAK",atm1+1,atm3+1)]


            qstartFileName = "qstart"
            qstartFilePath = os.path.join(ssmPath, qstartFileName)

            with open(qstartFilePath, 'w') as fh:
                fh.writelines("$rem\n")
                fh.writelines("JOBTYPE FORCE\n")
                fh.writelines("EXCHANGE B3LYP\n")
                fh.writelines("BASIS 6-31G**\n")
                fh.writelines("\n")
                fh.writelines("\n")
                fh.writelines("SCF_ALGORITHM ADIIS\n")
                fh.writelines("SCF_MAX_CYCLES 800\n")
                fh.writelines('SCF_CONVERGENCE 6\n')
                fh.writelines("\n")
                fh.writelines("UNRESTRICTED TRUE\n")
                fh.writelines("SYM_IGNORE TRUE\n")
                fh.writelines('SYMMETRY   FALSE\n')
                fh.writelines("\n")
                fh.writelines("INTERNAL_STABILITY TRUE\n")
                fh.writelines("INTERNAL_STABILITY_ITER 8\n")
                fh.writelines("\n")
                fh.writelines("XC_GRID 1\n")
                fh.writelines("$end\n")
                fh.writelines("\n")
                fh.writelines("\n")
                fh.writelines("$molecule\n")

                fh.writelines(f"0 {self.multiplicity}\n")

            isomerFileName = "ISOMERS0001"
            isomerFilePath = os.path.join(ssmPath, isomerFileName)

            with open(isomerFilePath, 'w') as fh:
                fh.writelines("\n")
                fh.writelines("NEW\n")
                fh.writelines(f"ADD {atm2+1} {atm3+1}\n")
                fh.writelines(f"ADD {atm2+1} {atm1+1}\n")
                fh.writelines(f"BREAK {atm1+1} {atm3+1}")
            
            src_file=os.path.join('./', 'opt_angle.xyz')
            dest_file = os.path.join('./scratch', 'initial0001.xyz')
        
            try:
        # Use cp command to copy and rename the file
                subprocess.run(['cp', src_file, dest_file], check=True)
        #   print(f"File {src_file} copied to {dest_file} and renamed to {new_name}")
            except subprocess.CalledProcessError as e:
                print(f"An error occurred while copying: {e}")

            subprocess.run(['sbatch', './scratch/slurm.sbatch'])
            
            # stk_se_de_gsm(path=path,stk_mol=complex_opt,multiplicity=self.multiplicity,driving_coordinates=driving_coordinates,rtype=2,
            #         #    ase_calculator=calculator.XTB(method='GFN2-xTB', uhf=(2)),
            #             ase_calculator=QChem(
            #             method="B3LYP",
            #             basis="6-31G*",
            #             multiplicity=self.multiplicity,
            #             nt=nt,
            #             max_scf_cycles='1000',
            #             SCF_CONVERGENCE='6',
            #             SCF_ALGORITHM='DIIS',
            #             UNRESTRICTED='TRUE',
            #             INTERNAL_STABILITY='TRUE',
            #             INTERNAL_STABILITY_ITER='8'))
        
        elif self.reaction_type==GLOBAL_VAR.REACTION_3c:
            atm1=atm_idx1 #oxygen
            atm2=atm_idx2 #hydrogen from OOH
            atm3=getFirstNeighbour(mol=self.molecule,index=atm2,target_atom='O') #O attached to H
            driving_coordinates = [("ADD",atm1+1,atm2+1 ), ("BREAK",atm2+1,atm3+1)]

            complex=place_molecules(mol1=self.mol1,index1=self.indexToAttack,
                                    mol2=self.mol2,index2=self.index2,distance=self.distance,offset=self.offset)
           


            # stk_se_de_gsm(path=path,stk_mol=complex_opt,multiplicity=self.multiplicity,driving_coordinates=driving_coordinates,ase_calculator=calculator.XTB())
        
        elif self.reaction_type==GLOBAL_VAR.REACTION_4a:
            atm1= attack_index # hydrogen #getFirstNeighbour(mol=self.molecule,index=indexToAttack,target_atom='H') ##hydrogen attached to indextoAttack
            atm2=atm_idx2 #oxygen of extraction
            atm3=atm_idx1 #carbon
            atm_Oc= getFirstNeighbour(mol=self.mol1,index=atm3,target_atom='O')
            atm_Oo=getFirstNeighbour(mol=complex,index=atm2,target_atom='O')
            driving_coordinates = [("ADD",atm1+1,atm2+1 ), ("BREAK",atm1+1,atm3+1 )]
            #print(f"{atm1},{atm2}")
            

            qstartFileName = "qstart"
            qstartFilePath = os.path.join(ssmPath, qstartFileName)

            with open(qstartFilePath, 'w') as fh:
                fh.writelines("$rem\n")
                fh.writelines("JOBTYPE FORCE\n")
                fh.writelines("EXCHANGE B3LYP\n")
                fh.writelines("BASIS 6-31G**\n")
                fh.writelines("\n")
                fh.writelines("\n")
                fh.writelines("SCF_ALGORITHM ADIIS\n")
                fh.writelines("SCF_MAX_CYCLES 800\n")
                fh.writelines('SCF_CONVERGENCE 6\n')
                fh.writelines("\n")
                fh.writelines("UNRESTRICTED TRUE\n")
                fh.writelines("SYM_IGNORE TRUE\n")
                fh.writelines('SYMMETRY   FALSE\n')
                fh.writelines("\n")
                fh.writelines("INTERNAL_STABILITY TRUE\n")
                fh.writelines("INTERNAL_STABILITY_ITER 8\n")
                fh.writelines("\n")
                fh.writelines("XC_GRID 1\n")
                fh.writelines("$end\n")
                fh.writelines("\n")
                fh.writelines("\n")
                fh.writelines("$molecule\n")

                fh.writelines(f"0 {self.multiplicity}\n")

            isomerFileName = "ISOMERS0001"
            isomerFilePath = os.path.join(ssmPath, isomerFileName)

            with open(isomerFilePath, 'w') as fh:
                fh.writelines("\n")
                fh.writelines("NEW\n")
                fh.writelines(f"ADD {atm1+1} {atm2+1}\n")
                fh.writelines(f"BREAK {atm1+1} {atm3+1}")
            
            complex_opt=constrained_opt_dih_BL(molecule=complex,atm_ind1=attack_index,
                                                atm_ind2=atm2,atm_ind3=atm_Oo,atm_ind4=atm3,atm_ind5=atm_Oc,distance=self.distance,multiplicity=self.multiplicity)
            
            src_file=os.path.join('./', 'opt_bond.xyz')
            dest_file = os.path.join('./scratch', 'initial0001.xyz')
        
            try:
        # Use cp command to copy and rename the file
                subprocess.run(['cp', src_file, dest_file], check=True)
        #   print(f"File {src_file} copied to {dest_file} and renamed to {new_name}")
            except subprocess.CalledProcessError as e:
                print(f"An error occurred while copying: {e}")
            
            subprocess.run(['sbatch', './scratch/slurm.sbatch'])




            # stk_se_de_gsm(path=path,stk_mol=complex_opt,multiplicity=self.multiplicity,driving_coordinates=driving_coordinates,rtype=2,
            #         # ase_calculator=calculator.XTB(method='GFN2-xTB', uhf=(1),max_iterations=500),
            #         ase_calculator=QChem(
            #             method="B3LYP",
            #             basis="6-31G*",
            #             multiplicity=self.multiplicity,
            #             nt=nt,
            #             max_scf_cycles='1000',
            #             SCF_CONVERGENCE='6',
            #             SCF_ALGORITHM='DIIS',
            #             UNRESTRICTED='TRUE',
            #             INTERNAL_STABILITY='TRUE',
            #             INTERNAL_STABILITY_ITER='8'
            #             ))
        
        elif self.reaction_type==GLOBAL_VAR.REACTION_4b: #has to be 2 of these
            atm1=self.indexToAttack  #getFirstNeighbour(mol=self.molecule,index=atm_idx1,target_atom='C')
            listOfCarbon=getAllNeighbour(mol=self.mol1,index=atm1,target_atom='C')
            # mol1=rdkit_mol_to_stk_mol(self.mol1)

            # newDir=Path('conf')
            # newDir.mkdir(parents=True,exist_ok=True)
            # os.chdir(newDir)

            # inConf=generalOptXTB(self.mol1,self.multiplicity)
            
            # with open("optStruc.xyz", "w") as file:
            #     file.write(MolToXYZBlock(inConf))
            # file.close()

            # command = ["crest", "optStruc.xyz", "--gfn2", "-T", "8", "-ewin", "5"]

            # # Execute the command
            # result = subprocess.run(command, stdout=subprocess.PIPE, stderr=subprocess.PIPE)

            # # Check the result and handle output or errors
            # if result.returncode == 0:
            #     print("CREST ran successfully!")
            #     print(result.stdout.decode())  # Print standard output
            # else:
            #     print("CREST encountered an error.")
            #     print(result.stderr.decode())

            # dir=Path.cwd()
            # file=os.path.join(dir,"crest_conformers.xyz")

            # string=load_stk_mol_list(file)
            # mol=string[0].to_rdkit_mol()
            # AllChem.EmbedMolecule(mol, AllChem.ETKDG())
            # os.chdir('../')


            # complex_opt=generalOpt(molecule=mol,multiplicity=self.multiplicity)

            
            qstartFileName = "qstart"
            qstartFilePath = os.path.join(ssmPath, qstartFileName)

            with open(qstartFilePath, 'w') as fh:
                fh.writelines("$rem\n")
                fh.writelines("JOBTYPE FORCE\n")
                fh.writelines("EXCHANGE B3LYP\n")
                fh.writelines("BASIS 6-31G*\n")
                fh.writelines("\n")
                fh.writelines("\n")
                fh.writelines("SCF_ALGORITHM RCA_DIIS\n")
                fh.writelines("SCF_MAX_CYCLES 800\n")
                fh.writelines('SCF_CONVERGENCE 6\n')
                fh.writelines("\n")
                fh.writelines("UNRESTRICTED TRUE\n")
                fh.writelines("SYM_IGNORE TRUE\n")
                fh.writelines('SYMMETRY   FALSE\n')
                fh.writelines("\n")
                # fh.writelines("INTERNAL_STABILITY TRUE\n")
                # fh.writelines("INTERNAL_STABILITY_ITER 8\n")
                fh.writelines("\n")
                fh.writelines("XC_GRID 1\n")
                fh.writelines("$end\n")
                fh.writelines("\n")
                fh.writelines("\n")
                fh.writelines("$molecule\n")

                fh.writelines(f"0 {self.multiplicity}\n")

            i=1
            for carbon in listOfCarbon:
                atm2=carbon
                # newDir=Path(f'break_idx_{carbon}')
                # newDir.mkdir(parents=True,exist_ok=True)
                # os.chdir(newDir)

                driving_coordinates = [("BREAK",atm1+1,atm2+1 )]

                isomerFileName = f"ISOMERS000{i}"
                isomerFilePath = os.path.join(ssmPath, isomerFileName)

                with open(isomerFilePath, 'w') as fh:
                    fh.writelines("\n")
                    fh.writelines("NEW\n")
                    fh.writelines(f"BREAK {atm1+1} {atm2+1}\n")

                complex_opt=generalOpt(molecule=self.mol1,multiplicity=self.multiplicity)
                # complex_opt=generalOptXTB(molecule=self.mol1,multiplicity=self.multiplicity)


                src_file=os.path.join('./', 'opt_bond.xyz')
                dest_file = os.path.join('./scratch', f'initial000{i}.xyz')
            
                try:
            # Use cp command to copy and rename the file
                    subprocess.run(['cp', src_file, dest_file], check=True)
            #   print(f"File {src_file} copied to {dest_file} and renamed to {new_name}")
                except subprocess.CalledProcessError as e:
                    print(f"An error occurred while copying: {e}")
                
                i=i+1
            
            subprocess.run(['sbatch', './scratch/slurm.sbatch'])
        
        elif self.reaction_type==GLOBAL_VAR.REACTION_4c:

            atm1=self.indexToAttack
            print(f"molecule: {Chem.MolToSmiles(self.mol1)}")
            
             # Check if atom at atm1 is oxygen
            atom = self.mol1.GetAtomWithIdx(atm1)
            if atom.GetSymbol() != 'O':
                print(f"Error: Atom at index {atm1} is {atom.GetSymbol()}, not oxygen (O).")
                print("Reaction 4c requires an oxygen atom for the reaction mechanism.")
            else:
                complex, HIndex = getConf4c(mol=self.mol1,multiplicity=2,attackIndex=atm1,cutOffDis=3.5)

                if complex==-1:
                    print("No Eligible conformer found for 4c")
                else:
                    # atm1=atm_idx1 #O atom
                    atm2=HIndex # H to extract
                    atm3=getFirstNeighbour(complex,index=HIndex,target_atom='C') #carbon attached to H

                
                    qstartFileName = "qstart"
                    qstartFilePath = os.path.join(ssmPath, qstartFileName)

                    with open(qstartFilePath, 'w') as fh:
                        fh.writelines("$rem\n")
                        fh.writelines("JOBTYPE FORCE\n")
                        fh.writelines("EXCHANGE B3LYP\n")
                        fh.writelines("BASIS 6-31G**\n")
                        fh.writelines("\n")
                        fh.writelines("\n")
                        fh.writelines("SCF_ALGORITHM ADIIS\n")
                        fh.writelines("SCF_MAX_CYCLES 800\n")
                        fh.writelines('SCF_CONVERGENCE 6\n')
                        fh.writelines("\n")
                        fh.writelines("UNRESTRICTED TRUE\n")
                        fh.writelines("SYM_IGNORE TRUE\n")
                        fh.writelines('SYMMETRY   FALSE\n')
                        fh.writelines("\n")
                        # fh.writelines("INTERNAL_STABILITY TRUE\n")
                        # fh.writelines("INTERNAL_STABILITY_ITER 8\n")
                        fh.writelines("\n")
                        fh.writelines("XC_GRID 1\n")
                        fh.writelines("$end\n")
                        fh.writelines("\n")
                        fh.writelines("\n")
                        fh.writelines("$molecule\n")

                        fh.writelines(f"0 {self.multiplicity}\n")

                    isomerFileName = "ISOMERS0001"
                    isomerFilePath = os.path.join(ssmPath, isomerFileName)

                    with open(isomerFilePath, 'w') as fh:
                        fh.writelines("\n")
                        fh.writelines("NEW\n")
                        fh.writelines(f"ADD {atm1+1} {atm2+1}\n")
                        fh.writelines(f"BREAK {atm2+1} {atm3+1}")
                    
                    complex_opt=generalOpt(molecule=complex,multiplicity=self.multiplicity)

                    src_file=os.path.join('./', 'opt_bond.xyz')
                    dest_file = os.path.join('./scratch', 'initial0001.xyz')
                
                    try:
                # Use cp command to copy and rename the file
                        subprocess.run(['cp', src_file, dest_file], check=True)
                #   print(f"File {src_file} copied to {dest_file} and renamed to {new_name}")
                    except subprocess.CalledProcessError as e:
                        print(f"An error occurred while copying: {e}")

                    
                    subprocess.run(['sbatch', './scratch/slurm.sbatch'])


                                              

                
        
        
        
        

