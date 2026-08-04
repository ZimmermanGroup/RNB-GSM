import pickle
import os
from pathlib import Path
import fnmatch
from atmospheric_reactions.parseGSMstring import prepareReactant
from atmospheric_reactions.MoleculeClass import Molecule
from atmospheric_reactions.getEnergies import getDeltaE, getEa
from atmospheric_reactions.run_config import load_config, iteration_dir, next_iteration_number
from updateEaFromCCSD import updatePickle, getEafromCCSD, getEaCorrection
from normalModeReprocess import enthalpyTS, enthalpyReactant
import pickle
from rdkit import Chem
from rdkit.Chem import Draw
from rdkit.Chem import Descriptors


def getProductsAddParent(base_path,parent):
    indices=parent.indicesOfAttack
    for index in indices:
        indPath=os.path.join(base_path,f'Attack_index_{index}')
        print(f'{indPath}')
        dataFile=os.path.join(indPath,"Data_File.txt")
        dataCCSD=os.path.join(indPath,"CCSDvsDFT.txt")
        reaction=[1,2,3,4]
        with open(dataFile, "w") as file , open(dataCCSD, "w") as ccsd_file:
            for number in reaction:
                    dirpath=os.path.join(indPath,f"Rxn_{number}")
                    current_dir_name = os.path.basename(dirpath)
                    print(f'{current_dir_name}')
                    dir_patterns=["Rxn_41", "Rxn_42"]
                    file_patterns=['stringfile.xyz0001','stringfile.xyz0002']
                    # Check if the current directory name matches any of the directory patterns
                    if fnmatch.fnmatch(current_dir_name,"Rxn_1"):
                        os.chdir(dirpath)
                        file.write("Rxn1\n")
                        for filename in os.listdir(dirpath):
                            if any(fnmatch.fnmatch(filename, file_pattern)  for file_pattern in file_patterns):
                                string=os.path.join(dirpath,filename)
                                deltaE_1=getDeltaE(string)
                                Ea_1=getEa(string)
                                paragsm=os.path.join(dirpath,"scratch/paragsm0001")
                                file.write(f"deltaE: {deltaE_1}, Ea: {Ea_1}\n")
                                with open(paragsm, 'r') as infile:
                                    # print(str(filename))
                                    for line in infile:
                                        if line.startswith(" opt_iters over"):
                                            file.write(f"{line}\n")
                        if not any(fnmatch.fnmatch(filename, file_patterns[0]) for filename in os.listdir(dirpath)):
                            deltaE_1=0
                            file.write(f"Rxn1 (Cl attack) did not occur \n")

                    if fnmatch.fnmatch(current_dir_name,"Rxn_2"):
                        file.write("Rxn2\n")
                        for filename in os.listdir(dirpath):
                            if any(fnmatch.fnmatch(filename, file_pattern) for file_pattern in file_patterns):
                                string=os.path.join(dirpath,filename)
                                deltaE_2=getDeltaE(string)
                                Ea_2=getEa(string)
                                paragsm=os.path.join(dirpath,"scratch/paragsm0001")
                                file.write(f"deltaE: {deltaE_2}, Ea: {Ea_2}\n")
                                with open(paragsm, 'r') as infile:
                                    # print(str(filename))
                                    for line in infile:
                                        if line.startswith(" opt_iters over"):
                                            file.write(f"{line}\n")
                                        
                        if not any(fnmatch.fnmatch(filename, file_patterns[0]) for filename in os.listdir(dirpath)):
                            deltaE_2=0
                            file.write(f"Rxn2 (O2* attach) did not occur \n")
                    
                    if fnmatch.fnmatch(current_dir_name,"Rxn_3"):
                        os.chdir(dirpath)
                        for dir2 in os.listdir(dirpath):
                            dirpath2=os.path.join(dirpath,dir2)
                            current_dir_name = os.path.basename(dirpath2)
                            if fnmatch.fnmatch(current_dir_name,"Rxn_31"):
                                file.write("Rxn31\n")
                                ccsd_file.write("Rxn31\n")
                                for filename in os.listdir(dirpath2):
                                    if any(fnmatch.fnmatch(filename, file_pattern) for file_pattern in file_patterns):
                                        string=os.path.join(dirpath2,filename)
                                        deltaE_3=getDeltaE(string)
                                        CCSD_dir=os.path.join(dirpath2,"SP")
                                        if os.path.isdir(CCSD_dir):
                                            Ea_ccsd=getEafromCCSD(CCSD_dir)
                                            # Ea_correction=getEaCorrection(CCSD_dir)
                                            Ea_correction=enthalpyTS(CCSD_dir)-enthalpyReactant(CCSD_dir)
                                            if Ea_ccsd is not None and Ea_correction is not None:
                                                Ea_31_T=Ea_ccsd+Ea_correction
                                            else:
                                                Ea_31_T=None

                                            if Ea_31_T is not None:
                                                ccsd_file.write(f"CCSD Ea : {Ea_ccsd}\n")
                                                ccsd_file.write(f"Ea correction : {Ea_correction}\n")
                                                ccsd_file.write(f"Total Ea : {Ea_31_T}\n")
                                                ccsd_file.write(f"DFT Ea : {getEa(string)}\n")
                                            else:
                                                ccsd_file.write(f"CCSD or freq calculation failed\n")
                                                Ea_31_T=getEa(string)
                                                ccsd_file.write(f"DFT Ea : {Ea_31_T}\n")
                                        else:
                                            Ea_31_T=getEa(string)
                                        paragsm=os.path.join(dirpath2,"scratch/paragsm0001")
                                        file.write(f"deltaE: {deltaE_3}, Ea: {Ea_31_T}\n")
                                        with open(paragsm, 'r') as infile:
                                            # print(str(filename))
                                            for line in infile:
                                                if line.startswith(" opt_iters over"):
                                                    file.write(f"{line}\n")
                                                
                                if not any(fnmatch.fnmatch(filename, file_patterns[0]) for filename in os.listdir(dirpath2)):
                                    deltaE_3=0
                                    Ea_31_T=1000
                                    print(f"Rxn3 (NO2* abstract) did not occur for triplet\n, Ea set to 1000")
                            
                            if fnmatch.fnmatch(current_dir_name,"Rxn_31s"):
                                file.write("Rxn31s\n")
                                ccsd_file.write("Rxn31s\n") 
                                for filename in os.listdir(dirpath2):
                                    if any(fnmatch.fnmatch(filename, file_pattern) for file_pattern in file_patterns):
                                        string=os.path.join(dirpath2,filename)
                                        deltaE_3s=getDeltaE(string)
                                        CCSD_dir=os.path.join(dirpath2,"SP")
                                        if os.path.isdir(CCSD_dir):
                                            Ea_ccsd=getEafromCCSD(CCSD_dir)
                                            # Ea_correction=getEaCorrection(CCSD_dir)
                                            Ea_correction=enthalpyTS(CCSD_dir)-enthalpyReactant(CCSD_dir)
                                            if Ea_ccsd is not None and Ea_correction is not None:
                                                    Ea_31_S=Ea_ccsd+Ea_correction
                                            else:
                                                    Ea_31_S=None
                                            if Ea_31_S is not None:
                                                ccsd_file.write(f"CCSD Ea : {Ea_ccsd}\n")
                                                ccsd_file.write(f"Ea correction : {Ea_correction}\n")
                                                ccsd_file.write(f"Total Ea : {Ea_31_S}\n")
                                                ccsd_file.write(f"DFT Ea : {getEa(string)}\n")
                                            else:
                                                ccsd_file.write(f"CCSD or freq calculation failed\n")
                            
                                                Ea_31_S=getEa(string)
                                                ccsd_file.write(f"DFT Ea : {Ea_31_S}\n")
                                        else:
                                            Ea_31_S=getEa(string)
                                        paragsm=os.path.join(dirpath2,"scratch/paragsm0001")
                                        file.write(f"deltaE: {deltaE_3s}, Ea: {Ea_31_S}\n")
                                        with open(paragsm, 'r') as infile:
                                            # print(str(filename))
                                            for line in infile:
                                                if line.startswith(" opt_iters over"):
                                                    file.write(f"{line}\n")
                                                
                                if not any(fnmatch.fnmatch(filename, file_patterns[0]) for filename in os.listdir(dirpath2)):
                                    deltaE_3s=0
                                    Ea_31_S=1000
                                    print(f"Rxn3 (NO2* abstract) did not occur for singlet\n, Ea set to 1000 ")
                    
                    if fnmatch.fnmatch(current_dir_name,"Rxn_4"):
                        os.chdir(dirpath)
                        for dir2 in os.listdir(dirpath):
                            dirpath2=os.path.join(dirpath,dir2)
                            current_dir_name = os.path.basename(dirpath2)
                            if fnmatch.fnmatch(current_dir_name, "Rxn_41"):
                                file.write("Rxn41\n")
                                ccsd_file.write("Rxn41\n")  
                                # print(f"Matched directory: {dirpath}")
                                for filename in os.listdir(dirpath2):
                                    # Check if the filename matches the file pattern
                                    if any(fnmatch.fnmatch(filename, file_pattern) for file_pattern in file_patterns) :
                                        string=os.path.join(dirpath2,filename)
                                        deltaE_41=getDeltaE(string)
                                        CCSD_dir=os.path.join(dirpath2,"SP")
                                        if os.path.isdir(CCSD_dir):
                                            Ea_ccsd=getEafromCCSD(CCSD_dir)
                                            # Ea_correction=getEaCorrection(CCSD_dir)
                                            Ea_correction=enthalpyTS(CCSD_dir)-enthalpyReactant(CCSD_dir)
                                            if Ea_ccsd is not None and Ea_correction is not None:
                                                Ea_41=Ea_ccsd+Ea_correction
                                            else:
                                                Ea_41=None
                                            
                                            if Ea_41 is not None:
                                                ccsd_file.write(f"CCSD Ea : {Ea_ccsd}\n")
                                                ccsd_file.write(f"Ea correction : {Ea_correction}\n")
                                                ccsd_file.write(f"Total Ea : {Ea_41}\n")
                                                ccsd_file.write(f"DFT Ea : {getEa(string)}\n")
                                            else:
                                                ccsd_file.write(f"CCSD or freq calculation failed\n")
                                                Ea_41=getEa(string)
                                                ccsd_file.write(f"DFT Ea : {Ea_41}\n")
                                        else:
                                            Ea_41=getEa(string)
                                        paragsm=os.path.join(dirpath2,"scratch/paragsm0001")
                                        file.write(f"deltaE: {deltaE_41}, Ea: {Ea_41}\n")
                                        with open(paragsm, 'r') as infile:
                                            # print(str(filename))
                                            for line in infile:
                                                if line.startswith(" opt_iters over"):
                                                    file.write(f"{line}\n")
                                            

                                        deltaE=deltaE_1+deltaE_2+deltaE_3+deltaE_41
                    
                                        if Ea_31_S<Ea_31_T:
                                            if Ea_41>Ea_31_S:
                                                product=Molecule(prepareReactant(string)[0],Ea=Ea_41,deltaE=deltaE,rds="H extraction")
                                                file.write(f"updated RDS: H extraction\n")
                                            elif Ea_41<Ea_31_S:
                                                product=Molecule(prepareReactant(string)[0],Ea=Ea_31_S,deltaE=deltaE,rds="NO2 abs (Sing)")
                                        elif Ea_31_T<Ea_31_S:
                                            if Ea_41>Ea_31_T:
                                                product=Molecule(prepareReactant(string)[0],Ea=Ea_41,deltaE=deltaE,rds="H extraction")
                                                file.write(f"updated RDS: H extraction\n")
                                            elif Ea_41<Ea_31_T:
                                                product=Molecule(prepareReactant(string)[0],Ea=Ea_31_T,deltaE=deltaE,rds="NO2 abs (Trip)")
                                        product.appendParent(molecule=parent)
                                        smile=Chem.MolToSmiles(product.molecule)

                                        filename='product.pickle'
                                        filepath=os.path.join(dirpath2,filename)

                                        with open(filepath, 'wb') as f:
                                            pickle.dump(product, f)

                                        draw_options = dict(legendFontSize=12)
                                        img = Draw.MolsToGridImage(mols=[product.molecule],molsPerRow=1, subImgSize=(500,500), legends=[f"Ea: {product.Ea} , deltaE: {product.deltaE}, RDS: {product.rds}"],legendFontSize=100)
                                        save_path=os.path.join(dirpath2,'product.png')
                                        img.save(save_path)

                                if not any(fnmatch.fnmatch(filename, file_patterns[0]) for filename in os.listdir(dirpath2)):
                                        
                                        file.write(f"Rxn41 (H abstract) did not occur\n")
                                        

                            elif fnmatch.fnmatch(current_dir_name, "Rxn_42"):
                                file.write("Rxn42\n")
                                ccsd_file.write("Rxn42\n")
                                # print(f"Matched directory: {dirpath}")
                                for filename in os.listdir(dirpath2):
                                    i=0
                                    # Check if the filename matches the file pattern
                                    if any(fnmatch.fnmatch(filename, file_pattern) for file_pattern in file_patterns) :
                                        i=i+1
                                        

                                        string=os.path.join(dirpath2,filename)
                                        deltaE_42=getDeltaE(string)
                                        CCSD_dir=os.path.join(dirpath2,f"SP_{filename}")
                                        if os.path.isdir(CCSD_dir):
                                            Ea_ccsd=getEafromCCSD(CCSD_dir)
                                            # Ea_correction=getEaCorrection(CCSD_dir)
                                            Ea_correction=enthalpyTS(CCSD_dir)-enthalpyReactant(CCSD_dir)
                                            if Ea_ccsd is not None and Ea_correction is not None:
                                                Ea_42=Ea_ccsd+Ea_correction
                                            else:
                                                Ea_42=None
                                            
                                            if Ea_42 is not None:
                                                ccsd_file.write(f"CCSD Ea : {Ea_ccsd}\n")
                                                ccsd_file.write(f"Ea correction : {Ea_correction}\n")
                                                ccsd_file.write(f"Total Ea : {Ea_42}\n")
                                                ccsd_file.write(f"DFT Ea : {getEa(string)}\n")
                                            else:
                                                ccsd_file.write(f"CCSD calculation failed\n")
                                                Ea_42=getEa(string)
                                                ccsd_file.write(f"DFT Ea : {Ea_42}\n")
                                        else:
                                            Ea_42=getEa(string)
                                        paragsm=os.path.join(dirpath2,f"scratch/paragsm000{i}")
                                        file.write(f"deltaE: {deltaE_42}, Ea: {Ea_42}\n")
                                        with open(paragsm, 'r') as infile:
                                            # print(str(filename))
                                            for line in infile:
                                                if line.startswith(" opt_iters over"):
                                                    file.write(f"{line}\n")
                                                
                                        deltaE=deltaE_1+deltaE_2+deltaE_3+deltaE_42
                                        # if Ea_42>Ea_31_S:
                                        #     product1=Molecule(prepareReactant(string)[0],Ea=Ea_42,deltaE=deltaE,rds="unimol Disso")
                                        # elif Ea_42<Ea_31_S and Ea_31_S<Ea_31_T:
                                        #     product1=Molecule(prepareReactant(string)[0],Ea=Ea_31_S,deltaE=deltaE,rds="NO2 abs (Sing)")
                                        # elif Ea_42<Ea_31_S and Ea_31_T<Ea_31_S:
                                        #     product1=Molecule(prepareReactant(string)[0],Ea=Ea_31_T,deltaE=deltaE,rds="NO2 abs (Trip)")
                                        # else:
                                        #     product1=None
                                        
                                        if Ea_31_S<Ea_31_T:
                                            if Ea_42>Ea_31_S:
                                                product1=Molecule(prepareReactant(string)[0],Ea=Ea_42,deltaE=deltaE,rds="unimol Disso")
                                            elif Ea_42<Ea_31_S:
                                                product1=Molecule(prepareReactant(string)[0],Ea=Ea_31_S,deltaE=deltaE,rds="NO2 abs (Sing)")
                                        elif Ea_31_T<Ea_31_S:
                                            if Ea_42>Ea_31_T:
                                                product1=Molecule(prepareReactant(string)[0],Ea=Ea_42,deltaE=deltaE,rds="unimol Disso")
                                            elif Ea_42<Ea_31_T:
                                                product1=Molecule(prepareReactant(string)[0],Ea=Ea_31_T,deltaE=deltaE,rds="NO2 abs (Trip)")
                                        else:
                                            product1=None

                                        if product1!=None:
                                            if Descriptors.ExactMolWt(product1.molecule)>0:
                                                product1.appendParent(molecule=parent)
                                                pickleFile=f'{filename}_P1.pickle'
                                                filepath=os.path.join(dirpath2,pickleFile)

                                                with open(filepath, 'wb') as f:
                                                    pickle.dump(product1, f)
                                                img = Draw.MolsToGridImage(mols=[product1.molecule],molsPerRow=1, subImgSize=(500,500), legends=[f"Ea: {product1.Ea} , deltaE: {product1.deltaE}, RDS: {product1.rds}"])
                                                save_path=os.path.join(dirpath2,f'{filename}_P1.png')
                                                img.save(save_path)
                                        
                                        # if Ea_42>Ea_31_S:
                                        #     product2=Molecule(prepareReactant(string)[1],Ea=Ea_42,deltaE=deltaE,rds="unimol Disso")
                                        # elif Ea_42<Ea_31_S and Ea_31_S<Ea_31_T:
                                        #     product2=Molecule(prepareReactant(string)[1],Ea=Ea_31_S,deltaE=deltaE,rds="NO2 abs (Sing)")
                                        # elif Ea_42<Ea_31_S and Ea_31_T<Ea_31_S:
                                        #     product2=Molecule(prepareReactant(string)[1],Ea=Ea_31_T,deltaE=deltaE,rds="NO2 abs (Trip)")
                                        # else:
                                        #     product2=None
                                        if Ea_31_S<Ea_31_T:
                                            if Ea_42>Ea_31_S:
                                                product2=Molecule(prepareReactant(string)[1],Ea=Ea_42,deltaE=deltaE,rds="unimol Disso")
                                            elif Ea_42<Ea_31_S:
                                                product2=Molecule(prepareReactant(string)[1],Ea=Ea_31_S,deltaE=deltaE,rds="NO2 abs (Sing)")
                                        elif Ea_31_T<Ea_31_S:
                                            if Ea_42>Ea_31_T:
                                                product2=Molecule(prepareReactant(string)[1],Ea=Ea_42,deltaE=deltaE,rds="unimol Disso")
                                            elif Ea_42<Ea_31_T:
                                                product2=Molecule(prepareReactant(string)[1],Ea=Ea_31_T,deltaE=deltaE,rds="NO2 abs (Trip)")
                                        else:
                                            product2=None
                                        
                                        if product2!=None:
                                            if Descriptors.ExactMolWt(product2.molecule)>0:
                                                product2.appendParent(molecule=parent)

                                                pickleFile=f'{filename}_P2.pickle'
                                                filepath=os.path.join(dirpath2,pickleFile)

                                                with open(filepath, 'wb') as f:
                                                    pickle.dump(product2, f)
                                                img = Draw.MolsToGridImage(mols=[product2.molecule],molsPerRow=1, subImgSize=(500,500), legends=[f"Ea: {product2.Ea} , deltaE: {product2.deltaE}, RDS: {product2.rds}"])
                                                save_path=os.path.join(dirpath2,f'{filename}_P2.png')
                                                img.save(save_path)
                                
                                if not any(fnmatch.fnmatch(filename, file_patterns[0]) for filename in os.listdir(dirpath2)):
                                        
                                    file.write(f"Rxn42 (uni dissociation) did not occur\n ")
                                        
                                    
                            elif fnmatch.fnmatch(current_dir_name, "Rxn_43"):
                                file.write("Rxn43\n")
                                ccsd_file.write("Rxn43\n")

                                # print(f"Matched directory: {dirpath2}")
                                for filename in os.listdir(dirpath2):
                                    # Check if the filename matches the file pattern
                                    if any(fnmatch.fnmatch(filename, file_pattern) for file_pattern in file_patterns) :
                                        string=os.path.join(dirpath2,filename)
                                        deltaE_43=getDeltaE(string)
                                        CCSD_dir=os.path.join(dirpath2,"SP")
                                        if os.path.isdir(CCSD_dir):
                                            Ea_ccsd=getEafromCCSD(CCSD_dir)
                                            # Ea_correction=getEaCorrection(CCSD_dir)
                                            Ea_correction=enthalpyTS(CCSD_dir)-enthalpyReactant(CCSD_dir)
                                            if Ea_ccsd is not None and Ea_correction is not None:
                                                Ea_43=Ea_ccsd+Ea_correction
                                            else:
                                                Ea_43=None
                                            
                                            if Ea_43 is not None:
                                                ccsd_file.write(f"CCSD Ea : {Ea_ccsd}\n")
                                                ccsd_file.write(f"Ea correction : {Ea_correction}\n")
                                                ccsd_file.write(f"Total Ea : {Ea_43}\n")
                                                ccsd_file.write(f"DFT Ea : {getEa(string)}\n")
                                            else:
                                                ccsd_file.write(f"CCSD calculation failed\n")
                                                Ea_43=getEa(string)
                                                ccsd_file.write(f"DFT Ea : {Ea_43}\n")
                                        else:
                                            Ea_43=getEa(string)
                                        paragsm=os.path.join(dirpath2,"scratch/paragsm0001")
                                        file.write(f"deltaE: {deltaE_43}, Ea: {Ea_43}\n")
                                        with open(paragsm, 'r') as infile:
                                            # print(str(filename))
                                            for line in infile:
                                                if line.startswith(" opt_iters over"):
                                                    file.write(f"{line}\n")
                                                
                                        
                                        deltaE=deltaE_1+deltaE_2+deltaE_3+deltaE_43
                                        # if Ea_43>Ea_31_S:
                                        #     product=Molecule(prepareReactant(string)[0],Ea=Ea_43,deltaE=deltaE,rds="unimol Disso")
                                        # elif Ea_43<Ea_31_S and Ea_31_S<Ea_31_T:
                                        #     product=Molecule(prepareReactant(string)[0],Ea=Ea_31_S,deltaE=deltaE,rds="NO2 abs (Sing)")
                                        # elif Ea_43<Ea_31_S and Ea_31_T<Ea_31_S:
                                        #     product=Molecule(prepareReactant(string)[0],Ea=Ea_31_T,deltaE=deltaE,rds="NO2 abs (Trip)")

                                        if Ea_31_S<Ea_31_T:
                                            if Ea_43>Ea_31_S:
                                                product=Molecule(prepareReactant(string)[0],Ea=Ea_43,deltaE=deltaE,rds="1,5 H shift")
                                                file.write(f"updated RDS: 1,5 H shift\n")
                                            elif Ea_43<Ea_31_S:
                                                product=Molecule(prepareReactant(string)[0],Ea=Ea_31_S,deltaE=deltaE,rds="NO2 abs (Sing)")
                                        elif Ea_31_T<Ea_31_S:
                                            if Ea_43>Ea_31_T:
                                                product=Molecule(prepareReactant(string)[0],Ea=Ea_43,deltaE=deltaE,rds="1,5 H shift")
                                                file.write(f"updated RDS: 1,5 H shift\n")
                                            elif Ea_43<Ea_31_T:
                                                product=Molecule(prepareReactant(string)[0],Ea=Ea_31_T,deltaE=deltaE,rds="NO2 abs (Trip)")
                                        
                                        product.appendParent(molecule=parent)
                                        smile=Chem.MolToSmiles(product.molecule)

                                        filename='product.pickle'
                                        filepath=os.path.join(dirpath2,filename)

                                        with open(filepath, 'wb') as f:
                                            pickle.dump(product, f)
                                        img=Draw.MolsToGridImage(mols=[product.molecule],molsPerRow=1, subImgSize=(500,500), legends=[f"Ea: {product.Ea} , deltaE: {product.deltaE}, RDS: {product.rds}"])
                                        save_path=os.path.join(dirpath2,'product.png')
                                        img.save(save_path)
                                
                                if not any(fnmatch.fnmatch(filename, file_patterns[0]) for filename in os.listdir(dirpath2)):
                                        
                                    file.write(f"Rxn43 (uni isomerization) did not occur\n ")


cfg = load_config()
# Defaults to the most recently created generation; pass a different
# iteration number to iteration_dir(cfg, n) below to process an older one.
base_path = iteration_dir(cfg, next_iteration_number(cfg) - 1)
for dir,  _, filenames  in os.walk(base_path):
    current_dir_name = os.path.basename(dir)
    # print(filenames)
    for file in filenames:
        # Check if the filename matches the file pattern
        if fnmatch.fnmatch(file, 'parent.pickle'):
            filepath=os.path.join(dir,file)
            file=open(filepath,'rb')
            parent=pickle.load(file)
            getProductsAddParent(dir,parent=parent)