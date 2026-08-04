import os
from pathlib import Path
import subprocess
import atmospheric_reactions
from atmospheric_reactions.Reaction_Class_CPP import Reaction
from atmospheric_reactions.MoleculeClass import Molecule
from atmospheric_reactions.run_config import load_config
from rdkit import Chem
import pickle

# subprocess.run(['sbatch', f'--array={0-4}', '../../tests/aimnet_degsm.py'])

cfg = load_config()

arrayPath=str(cfg.job_array_script)
# This script is copied into each Reactant_<i>/ directory (see
# Iteration_setup.py) and run from there, so `path` is wherever the copy
# actually lives rather than a fixed location.
path=Path(__file__).resolve().parent
ssmDir=f'{cfg.ssm_template_dir}/./'


os.chdir(path)
filepath=os.path.join(path,'parent.pickle')
with open(filepath, 'rb') as f:
  parent=pickle.load(f)


attackIndex= parent.indicesOfAttack

# subprocess.run(['sbatch', f'--array={0-len(alkaneIndex)}', '../../tests/aimnet_degsm.py'])


for index in attackIndex:
        smile=Chem.MolToSmiles(parent.molecule)
        print(smile)
        indexDir=Path(f'Attack_index_{index}')
        # indexDir.mkdir(parents=True,exist_ok=True)
        os.chdir(indexDir)
        print(f"is in ",Path.cwd())

        newDir=Path('Rxn_1')
        reaction_type=1
        # newDir.mkdir(parents=True,exist_ok=True)
        os.chdir(newDir)
        # print(f"is in ",Path.cwd())
        # destDir=Path.cwd()
        # try:
        #   subprocess.run(['cp', '-r', ssmDir ,destDir], check=True)
        #   print(f"Contents copied from {ssmDir} to {destDir}")
        # except subprocess.CalledProcessError as e:
        #   print(f"An error occurred while copying: {e}")

        # reaction=Reaction(reaction=reaction_type, molecule=alkane.molecule, index=index)
        # reaction.perform()


        subprocess.run(['sbatch', f'--array={reaction_type}',arrayPath,str(index),str(reaction_type),smile],capture_output=True, text=True)
        
        # os.chdir('../../')
        


        os.chdir("../")
        print(f"is in ",Path.cwd())
        newDir=Path('Rxn_2')
        # newDir.mkdir(parents=True,exist_ok=True)
        os.chdir(newDir)
        reaction_type=2

        print(f"is in ",Path.cwd())

        # destDir=Path.cwd()
        # try:
        #   subprocess.run(['cp', '-r', ssmDir ,destDir], check=True)
        #   print(f"Contents copied from {ssmDir} to {destDir}")
        # except subprocess.CalledProcessError as e:
        #   print(f"An error occurred while copying: {e}")
        
        subprocess.run(['sbatch', f'--array={reaction_type}',arrayPath,str(index),str(reaction_type),smile],capture_output=True, text=True)


        # reaction2=Reaction(reaction=GLOBAL_VAR.REACTION_2,molecule=reactant2,index=indextoAttack)
        # reaction2.perform()

        #file2=("grown_string_000.xyz")

        #reactant3=Molecule(prepareReactant(file2)[0])
        #indextoAttack=reactant3.indicesOfAttack

        os.chdir("../")
        print(f"is in ",Path.cwd())
        newDir=Path('Rxn_3')
        # newDir.mkdir(parents=True,exist_ok=True)
        os.chdir(newDir)

        newDir=Path('Rxn_31')
        # newDir.mkdir(parents=True,exist_ok=True)
        os.chdir(newDir)
        reaction_type=31

        # destDir=Path.cwd()
        # try:
        #   subprocess.run(['cp', '-r', ssmDir ,destDir], check=True)
        #   print(f"Contents copied from {ssmDir} to {destDir}")
        # except subprocess.CalledProcessError as e:
        #   print(f"An error occurred while copying: {e}")
        subprocess.run(['sbatch', f'--array={reaction_type}',arrayPath,str(index),str(reaction_type),smile],capture_output=True, text=True)

        os.chdir('../')
        

        # newDir=Path('Rxn_32')
        # # newDir.mkdir(parents=True,exist_ok=True)
        # os.chdir(newDir)
        # reaction_type=32


        # # destDir=Path.cwd()
        # # try:
        # #   subprocess.run(['cp', '-r', ssmDir ,destDir], check=True)
        # #   print(f"Contents copied from {ssmDir} to {destDir}")
        # # except subprocess.CalledProcessError as e:
        # #   print(f"An error occurred while copying: {e}")
        # subprocess.run(['sbatch', f'--array={reaction_type}',arrayPath,str(index),str(reaction_type),smile],capture_output=True, text=True)
       
        # os.chdir('../')

        newDir=Path('Rxn_31s')
        # newDir.mkdir(parents=True,exist_ok=True)
        os.chdir(newDir)
        reaction_type=311

        # destDir=Path.cwd()
        # try:
        #   subprocess.run(['cp', '-r', ssmDir ,destDir], check=True)
        #   print(f"Contents copied from {ssmDir} to {destDir}")
        # except subprocess.CalledProcessError as e:
        #   print(f"An error occurred while copying: {e}")
        subprocess.run(['sbatch', f'--array={reaction_type}',arrayPath,str(index),str(reaction_type),smile],capture_output=True, text=True)


        os.chdir('../../')
        print(f"is in ",Path.cwd())

        #reaction3a=Reaction(reaction=GLOBAL_VAR.REACTION_3a,molecule=reactant3,index=indextoAttack)
        #reaction3b=Reaction(reaction=GLOBAL_VAR.REACTION_3b,molecule=reactant3,index=indextoAttack)
        #reaction3c=Reaction(reaction=GLOBAL_VAR.REACTION_3c,molecule=reactant3,index=indextoAttack)
        #reaction3a.perform()

        # file3a=("grown_string_000.xyz")
        # reactant4=Molecule(prepareReactant(file3a)[0])
        
        print(f"is in ",Path.cwd())
        newDir=Path('Rxn_4')
        # newDir.mkdir(parents=True,exist_ok=True)
        os.chdir(newDir)

        newDir=Path('Rxn_41')
        # newDir.mkdir(parents=True,exist_ok=True)
        os.chdir(newDir)
        reaction_type=41

        # destDir=Path.cwd()
        # try:
        #   subprocess.run(['cp', '-r', ssmDir ,destDir], check=True)
        #   print(f"Contents copied from {ssmDir} to {destDir}")
        # except subprocess.CalledProcessError as e:
        #   print(f"An error occurred while copying: {e}")
        subprocess.run(['sbatch', f'--array={reaction_type}',arrayPath,str(index),str(reaction_type),smile],capture_output=True, text=True)

        os.chdir('../')

        newDir=Path('Rxn_42')
        # newDir.mkdir(parents=True,exist_ok=True)
        os.chdir(newDir)
        reaction_type=42

        # destDir=Path.cwd()
        # try:
        #   subprocess.run(['cp', '-r', ssmDir ,destDir], check=True)
        #   print(f"Contents copied from {ssmDir} to {destDir}")
        # except subprocess.CalledProcessError as e:
        #   print(f"An error occurred while copying: {e}")
        subprocess.run(['sbatch', f'--array={reaction_type}',arrayPath,str(index),str(reaction_type),smile],capture_output=True, text=True)

        os.chdir('../')

        newDir=Path('Rxn_43')
        # newDir.mkdir(parents=True,exist_ok=True)
        os.chdir(newDir)
        reaction_type=43

        # destDir=Path.cwd()
        # try:
        #   subprocess.run(['cp', '-r', ssmDir ,destDir], check=True)
        #   print(f"Contents copied from {ssmDir} to {destDir}")
        # except subprocess.CalledProcessError as e:
        #   print(f"An error occurred while copying: {e}")
        subprocess.run(['sbatch', f'--array={reaction_type}',arrayPath,str(index),str(reaction_type),smile],capture_output=True, text=True)

        os.chdir('../')


        print(f"is in ",Path.cwd())

        #indexOfRad=reactant4.indicesOfAttack
        #indextoAttack=getFirstNeighbour(mol=reactant4,index=indexOfRad,target_atom='C')

        #reaction4a=Reaction(reaction=GLOBAL_VAR.REACTION_4a,molecule=reactant4,index=indextoAttack)
        #reactant4b=Reaction(reaction=GLOBAL_VAR.REACTION_4b,molecule=reactant4,index=indextoAttack)
        #reaction4a.perform()

        #file4a=()
        #product4a=Molecule(prepareReactant(file4a)[0])

        #products1stIter.append(product4a)
        #product4a.append_parent(molecule=molecule)
        os.chdir("../../")
        print(f"is in ",Path.cwd())