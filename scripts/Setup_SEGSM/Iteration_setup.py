import os
from pathlib import Path
import subprocess
import atmospheric_reactions
from atmospheric_reactions.Reaction_Class_CPP import Reaction
from atmospheric_reactions.MoleculeClass import Molecule
from rdkit import Chem
import pickle
from rdkit.Chem import Draw,rdMolDescriptors
import fnmatch

# subprocess.run(['sbatch', f'--array={0-4}', '../../tests/aimnet_degsm.py'])



# subprocess.run(['sbatch', f'--array={0-len(alkaneIndex)}', '../../tests/aimnet_degsm.py'])

arrayPath='/home/paraspb/Atmospheric/Atmospheric-Reactions/scripts/templates/job_array_ver1.py'
goreaction_path='/home/paraspb/Atmospheric/Atmospheric-Reactions/scripts/templates/goReactions.py'
path=''
ssmDir='/export/zimmerman/paraspb/Atmospheric/Atmospheric-Reactions/codes/main/ssm/./'
prodDir='/home/paraspb/Atmospheric/Atmospheric-Reactions/Reactants_Directory/'


reactants=[]
all_reactants=[]
pastReactant=[]
filepath=os.path.join(path,'UniqueProducts.pickle')
# picklefile=open(filepath,'rb')
with open(filepath, 'rb') as f:
  while True:
          try:
              reactants.append(pickle.load(f))
          except EOFError:
              break
# print(reactants)
reactantLogFile='Reactant_Log_2MethylPentane.txt'
RLfiledir=os.path.join(prodDir,reactantLogFile)
with open(RLfiledir,'a') as f:
  pass
for dirpath, _, filenames in os.walk(prodDir):
   for file in filenames:
      if file.endswith('.txt') and fnmatch.fnmatch(file,'Reactant_*'):
         fileDir=os.path.join(prodDir,file)
         with open(fileDir,'rb') as f:
            lines=f.readlines()
            reacted=[line.strip().decode() for line in lines]
            for reactSmile in reacted:
               all_reactants.append(reactSmile)
print(all_reactants)
ARlen=len(all_reactants)

for reactant in reactants:
  canSmile=Chem.MolToSmiles(reactant.molecule,canonical=True)

  if any(canSmile in x for x in all_reactants):
    pastReactant.append(reactant)
    continue
  else:
    os.chdir(Path(path))
    attackIndex=reactant.indicesOfAttack
    print(attackIndex)
    smile=Chem.MolToSmiles(reactant.molecule,canonical=True)
    print(smile)

    newDir=Path(f'Reactant_{reactants.index(reactant)}')
    newDir.mkdir(parents=True,exist_ok=True)
    os.chdir(newDir)
    molDir=Path.cwd()
    try:
        subprocess.run(['cp', '-r', goreaction_path ,molDir], check=True)
        print(f"goReaction Copied")
    except subprocess.CalledProcessError as e:
        print(f"An error occurred while copying: {e}")
    
    filename='parent.pickle'
    filepath=os.path.join(molDir,filename)
    with open(filepath, 'wb') as f:
      pickle.dump(reactant, f)
    img = Draw.MolToImage(reactant.molecule)
    save_path=os.path.join(Path.cwd(),'reactant.png')
    img.save(save_path)

    with open(RLfiledir,'a') as f:
      f.write(canSmile+'\n')
    all_reactants.append(canSmile)
    

    

    for index in attackIndex:
      os.chdir(Path(molDir))
      indexDir=Path(f'Attack_index_{index}')
      indexDir.mkdir(parents=True,exist_ok=True)
      os.chdir(indexDir)
      print(f"is in ",Path.cwd())

      newDir=Path('Rxn_1')
      reaction_type=1
      newDir.mkdir(parents=True,exist_ok=True)
      os.chdir(newDir)
      print(f"is in ",Path.cwd())
      destDir=Path.cwd()
      try:
        subprocess.run(['cp', '-r', ssmDir ,destDir], check=True)
        print(f"Contents copied from {ssmDir} to {destDir}")
      except subprocess.CalledProcessError as e:
        print(f"An error occurred while copying: {e}")

      # reaction=Reaction(reaction=reaction_type, molecule=alkane.molecule, index=index)
      # reaction.perform()


      subprocess.run(['sbatch', f'--array={reaction_type}',arrayPath,str(index),str(reaction_type),smile],capture_output=True, text=True)
      
      # os.chdir('../../')
      


      os.chdir("../")
      print(f"is in ",Path.cwd())
      newDir=Path('Rxn_2')
      newDir.mkdir(parents=True,exist_ok=True)
      os.chdir(newDir)
      reaction_type=2

      print(f"is in ",Path.cwd())

      destDir=Path.cwd()
      try:
        subprocess.run(['cp', '-r', ssmDir ,destDir], check=True)
        print(f"Contents copied from {ssmDir} to {destDir}")
      except subprocess.CalledProcessError as e:
        print(f"An error occurred while copying: {e}")
      
      subprocess.run(['sbatch', f'--array={reaction_type}',arrayPath,str(index),str(reaction_type),smile],capture_output=True, text=True)


      # reaction2=Reaction(reaction=GLOBAL_VAR.REACTION_2,molecule=reactant2,index=indextoAttack)
      # reaction2.perform()

      #file2=("grown_string_000.xyz")

      #reactant3=Molecule(prepareReactant(file2)[0])
      #indextoAttack=reactant3.indicesOfAttack

      os.chdir("../")
      print(f"is in ",Path.cwd())
      newDir=Path('Rxn_3')
      newDir.mkdir(parents=True,exist_ok=True)
      os.chdir(newDir)

      newDir=Path('Rxn_31')
      newDir.mkdir(parents=True,exist_ok=True)
      os.chdir(newDir)
      reaction_type=31

      destDir=Path.cwd()
      try:
        subprocess.run(['cp', '-r', ssmDir ,destDir], check=True)
        print(f"Contents copied from {ssmDir} to {destDir}")
      except subprocess.CalledProcessError as e:
        print(f"An error occurred while copying: {e}")
      subprocess.run(['sbatch', f'--array={reaction_type}',arrayPath,str(index),str(reaction_type),smile],capture_output=True, text=True)

      os.chdir('../')
      

      # newDir=Path('Rxn_32')
      # newDir.mkdir(parents=True,exist_ok=True)
      # os.chdir(newDir)
      # reaction_type=32


      # destDir=Path.cwd()
      # try:
      #   subprocess.run(['cp', '-r', ssmDir ,destDir], check=True)
      #   print(f"Contents copied from {ssmDir} to {destDir}")
      # except subprocess.CalledProcessError as e:
      #   print(f"An error occurred while copying: {e}")
      # # subprocess.run(['sbatch', f'--array={reaction_type}',arrayPath,str(index),str(reaction_type),smile],capture_output=True, text=True)
    
      # os.chdir('../')

      newDir=Path('Rxn_31s')
      newDir.mkdir(parents=True,exist_ok=True)
      os.chdir(newDir)
      reaction_type=311

      destDir=Path.cwd()
      try:
        subprocess.run(['cp', '-r', ssmDir ,destDir], check=True)
        print(f"Contents copied from {ssmDir} to {destDir}")
      except subprocess.CalledProcessError as e:
        print(f"An error occurred while copying: {e}")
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
      newDir.mkdir(parents=True,exist_ok=True)
      os.chdir(newDir)

      newDir=Path('Rxn_41')
      newDir.mkdir(parents=True,exist_ok=True)
      os.chdir(newDir)
      reaction_type=41

      destDir=Path.cwd()
      try:
        subprocess.run(['cp', '-r', ssmDir ,destDir], check=True)
        print(f"Contents copied from {ssmDir} to {destDir}")
      except subprocess.CalledProcessError as e:
        print(f"An error occurred while copying: {e}")
      subprocess.run(['sbatch', f'--array={reaction_type}',arrayPath,str(index),str(reaction_type),smile],capture_output=True, text=True)

      os.chdir('../')

      newDir=Path('Rxn_42')
      newDir.mkdir(parents=True,exist_ok=True)
      os.chdir(newDir)
      reaction_type=42

      destDir=Path.cwd()
      try:
        subprocess.run(['cp', '-r', ssmDir ,destDir], check=True)
        print(f"Contents copied from {ssmDir} to {destDir}")
      except subprocess.CalledProcessError as e:
        print(f"An error occurred while copying: {e}")
      subprocess.run(['sbatch', f'--array={reaction_type}',arrayPath,str(index),str(reaction_type),smile],capture_output=True, text=True)

      os.chdir('../')

      newDir=Path('Rxn_43')
      newDir.mkdir(parents=True,exist_ok=True)
      os.chdir(newDir)
      reaction_type=43

      destDir=Path.cwd()
      try:
        subprocess.run(['cp', '-r', ssmDir ,destDir], check=True)
        print(f"Contents copied from {ssmDir} to {destDir}")
      except subprocess.CalledProcessError as e:
        print(f"An error occurred while copying: {e}")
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

reactmol=[reactant.molecule for reactant in pastReactant]
# print(len(reactant))
# print(len(pastReactant))
# print(ARlen)
# img = Draw.MolsToGridImage(reactmol, molsPerRow=4, subImgSize=(200,200))
    
#     # Save the image to the specified path
# save_path=os.path.join(path,'Already_reacted.png')
# img.save(save_path)