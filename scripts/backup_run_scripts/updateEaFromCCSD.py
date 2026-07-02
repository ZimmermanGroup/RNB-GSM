from pathlib import Path
import fnmatch
import os
import pickle


def getEafromCCSD(path):
    reactant_path=Path(path)/"Reactant"/"cc.out"
    TS_path=Path(path)/"TS"/"cc.out"

    with open(reactant_path, 'r') as f:
        calc_successful = False
        for line in f:
            if "CCSD(T) total energy" in line:
                calc_successful = True
                reactant_Ea = float(line.split()[4])
                break
        if not calc_successful:
            print (f"error in CCSD in {reactant_path}")
            return None
    with open(TS_path, 'r') as f:
        calc_successful = False
        for line in f:
            if "CCSD(T) total energy" in line:
                TS_Ea = float(line.split()[4])
                calc_successful = True
                break
        if not calc_successful:
            print (f"error in CCSD in {TS_path}")
            return None

    Ea = (TS_Ea - reactant_Ea)*627.5095 #kcal/mol
    return Ea

def getEaCorrection(CCSD_path):
    reactant_path=Path(CCSD_path)/"Reactant"/"freq"/'01.inp.out'
    TS_path=Path(CCSD_path)/"TS"/"freq"/'01.inp.out'

    if not reactant_path.exists() and not TS_path.exists():
        return 0
    with open(reactant_path, 'r') as f:
        calc_successful = False
        for line in f:
            if "Zero point vibrational energy" in line:
                calc_successful = True
                reactant_Ea = float(line.split()[4])
                break
        if not calc_successful:
            print (f"error in freq in {reactant_path}")
            return None
    with open(TS_path, 'r') as f:
        calc_successful = False
        for line in f:
            if "Zero point vibrational energy" in line:
                TS_Ea = float(line.split()[4])
                calc_successful = True
                break
        if not calc_successful:
            print (f"error in freq in {TS_path}")
            return None

    Ea = TS_Ea - reactant_Ea
    return Ea



def updatePickle(CCSD_path, pickle_path,log_path=None):
    Ea=getEafromCCSD(CCSD_path)
    with open(pickle_path, 'rb') as f:
        product=pickle.load(f)
        print(f"Original Ea for {product.rds}: {product.Ea:.6f} Kcal/mol")
        OG_Ea=product.Ea
        product.Ea=Ea

    with open(pickle_path, 'wb') as f:
        pickle.dump(product, f)

    with open(pickle_path, 'rb') as f:
        updated_product=pickle.load(f)
        if log_path is not None:
            with open(log_path, "a") as log_file:
                log_file.write(f"Updated Ea for {updated_product.rds} from {OG_Ea:.6f} to {updated_product.Ea:.6f} Kcal/mol\n at {pickle_path}\n")
        print(f"Updated Ea for {updated_product.rds}: {updated_product.Ea:.6f} Kcal/mol")

base_path='/home/paraspb/Atmospheric/Atmospheric-Reactions/codes/main/Pentane-test/Iteration-2/Reactant_5/'
log_path = Path(base_path) / "Ea_update_log.txt"
for dir,  _, filenames  in os.walk(base_path):
    current_dir_name = os.path.basename(dir)
    # print(filenames)
    if current_dir_name not in {"Rxn_41", "Rxn_42", "Rxn_43"}:
        continue

    pattern1= 'stringfile.xyz0001_*.pickle'
    pattern2= 'stringfile.xyz0002_*.pickle '
    for file in filenames:
        # Check if the filename matches the file pattern
        if fnmatch.fnmatch(file, 'product.pickle'):
            filepath=os.path.join(dir,file)
            file=open(filepath,'rb')
            product=pickle.load(file)
            RDS=getattr(product,'rds')
            
            if RDS=='NO2 abs (Sing)':
                dir_path=Path(dir).parents[1]/"Rxn_3/Rxn_31s/SP" 
                if not (Path(dir_path)).exists():
                    print(f"Need CCSD calculation at : {dir_path}")
                    with open(log_path, "a") as f:
                        f.write(f"Need CCSD calculation at : {dir_path}\n")
                else:
                    updatePickle(dir_path, filepath,log_path)
            elif RDS=='NO2 abs (Trip)':
                dir_path=Path(dir).parents[1]/"Rxn_3/Rxn_31/SP" 
                if not (Path(dir_path)).exists():
                    print(f"Need CCSD calculation at : {dir_path}")
                    with open(log_path, "a") as f:
                        f.write(f"Need CCSD calculation at : {dir_path}\n")
                else:
                    updatePickle(dir_path, filepath,log_path)
            
            elif RDS=='1,5 H shift':
                dir_path=Path(dir)/"SP"
                if not (Path(dir_path)).exists():
                    print(f"Need CCSD calculation at : {dir_path}")
                    with open(log_path, "a") as f:
                        f.write(f"Need CCSD calculation at : {dir_path}\n")
                else:
                    updatePickle(dir_path, filepath,log_path)
            
            elif RDS=='H extraction':
                dir_path=Path(dir)/"SP"
                if not (Path(dir_path)).exists():
                    print(f"Need CCSD calculation at : {dir_path}")
                    with open(log_path, "a") as f:
                        f.write(f"Need CCSD calculation at : {dir_path}\n")
                else:
                    updatePickle(dir_path, filepath,log_path)
        
        else:
            matched_i = None
            for i in (1, 2):
                if fnmatch.fnmatch(file, f"stringfile.xyz000{i}_*.pickle"):
                    matched_i = i

                    break
            if matched_i is None:
                continue
            filepath=os.path.join(dir,file)
            file=open(filepath,'rb')
            product=pickle.load(file)
            RDS=getattr(product,'rds')

            if RDS=='unimol Disso':
                string_file=f'stringfile.xyz000{matched_i}'
                dir_path=Path(dir)/f"SP_{string_file}"
                if not (Path(dir_path)).exists():
                    print(f"Need CCSD calculation at : {dir_path}")
                    with open(log_path, "a") as f:
                        f.write(f"Need CCSD calculation at : {dir_path}\n")
                else:
                    updatePickle(dir_path, filepath,log_path)
            elif RDS=='NO2 abs (Sing)':
                dir_path=Path(dir).parents[1]/"Rxn_3/Rxn_31s/SP" 
                if not (Path(dir_path)).exists():
                    print(f"Need CCSD calculation at : {dir_path}")
                    with open(log_path, "a") as f:
                        f.write(f"Need CCSD calculation at : {dir_path}\n")
                else:
                    updatePickle(dir_path, filepath,log_path)

            elif RDS=='NO2 abs (Trip)':
                dir_path=Path(dir).parents[1]/"Rxn_3/Rxn_31/SP" 
                if not (Path(dir_path)).exists():
                    print(f"Need CCSD calculation at : {dir_path}")
                    with open(log_path, "a") as f:
                        f.write(f"Need CCSD calculation at : {dir_path}\n")
                else:
                    updatePickle(dir_path, filepath,log_path)

            elif RDS=='1,5 H shift':
                dir_path=Path(dir)/"SP"
                if not (Path(dir_path)).exists():
                    print(f"Need CCSD calculation at : {dir_path}")
                    with open(log_path, "a") as f:
                        f.write(f"Need CCSD calculation at : {dir_path}\n")
                else:
                    updatePickle(dir_path, filepath,log_path)
        
            elif RDS=='H extraction':
                dir_path=Path(dir)/"SP"
                if not (Path(dir_path)).exists():
                    print(f"Need CCSD calculation at : {dir_path}")
                    with open(log_path, "a") as f:
                        f.write(f"Need CCSD calculation at : {dir_path}\n")
                else:
                    updatePickle(dir_path, filepath,log_path)

        

# Ea=getEafromCCSD("/home/paraspb/Atmospheric/Atmospheric-Reactions/codes/main/Pentane-test/Iteration-1/Attack_index_0/Rxn_3/Rxn_31s/SP")
# pickle_file="/home/paraspb/Atmospheric/Atmospheric-Reactions/codes/main/Pentane-test/Iteration-1/Attack_index_0/Rxn_3/Rxn_31s/SP/product.pickle"
# with open(pickle_file, 'rb') as f:
#     product=pickle.load(f)
#     print(f"Original Ea for {product.rds}: {product.Ea:.6f} Kcal/mol")
#     product.Ea=Ea

# with open(pickle_file, 'wb') as f:
#     pickle.dump(product, f)

# with open(pickle_file, 'rb') as f:
#     updated_product=pickle.load(f)
#     print(f"Updated Ea for {updated_product.rds}: {updated_product.Ea:.6f} Kcal/mol")