import pickle
import os
from pathlib import Path
import fnmatch
import subprocess
from atmospheric_reactions.parseGSMstring import prepareReactant, extract_reactant_ts_product
from atmospheric_reactions.MoleculeClass import Molecule
from atmospheric_reactions.getEnergies import getDeltaE, getEa
import pickle
from rdkit import Chem
from rdkit.Chem import Draw
from rdkit.Chem import Descriptors

CCSD_file_dir=Path('/home/paraspb/Atmospheric/Atmospheric-Reactions/scripts/templates/CCSD(T)')
CCSD_IS_dir=Path('/home/paraspb/Atmospheric/Atmospheric-Reactions/scripts/templates/CCSD(T)_IS')

freq_file_dir=Path('/home/paraspb/Atmospheric/Atmospheric-Reactions/scripts/templates/freq')
freq_file_dir_IS=Path('/home/paraspb/Atmospheric/Atmospheric-Reactions/scripts/templates/freq_IS')

def validate_CCSDT(dir,string_file=None):
    rxn_dir=Path(dir)
    if string_file is None:
        SP_dir=Path(rxn_dir)/"SP"
    else:
        SP_dir=Path(rxn_dir)/f"SP_{string_file}"

    sp_existed = SP_dir.exists()
    status = "exists" if sp_existed else "missing"

    return sp_existed, SP_dir


def checkIfCalcRunning(path):
    reactant_path=Path(path)/"Reactant"/"cc.out"
    TS_path=Path(path)/"TS"/"cc.out"

    if not reactant_path.exists() or not TS_path.exists():
        print(f"CCSD output file missing in {path}")
        return "missing_or_failed", None

    def read_status(out_path):
        has_scf = False
        has_ccsdt = False
        with open(out_path, 'r') as f:
            for line in f:
                if "SCF   energy" in line:
                    has_scf = True
                if "CCSD(T) total energy" in line:
                    has_ccsdt = True
        return has_scf, has_ccsdt

    reactant_has_scf, reactant_has_ccsdt = read_status(reactant_path)
    ts_has_scf, ts_has_ccsdt = read_status(TS_path)

    if reactant_has_ccsdt and ts_has_ccsdt:
        return "complete", 0.0
    if reactant_has_scf or ts_has_scf:
        return "running_or_partial", None

    print(f"CCSD outputs found but no SCF/CCSD(T) markers in {path}")
    return "missing_or_failed", None

def log_freq_setup(log_path, freq_dir, existed, status, submitted):
    with open(log_path, "a") as handle:
        handle.write(
            f"Freq_dir: {freq_dir} | existed: {existed} | status: {status} | submitted: {submitted}\n"
        )

def set_up_freq(dir, Freq_file_dir=None, log_path=None):
    freq_dir=Path(dir)/'freq'

    freq_existed = freq_dir.exists()
    status = "exists" if freq_existed else "missing"

    if log_path is not None:
        log_freq_setup(log_path, freq_dir, freq_existed, status, not freq_existed)

    if freq_existed:
        return

    freq_dir.mkdir(parents=True, exist_ok=True)

    molecule_file=Path(dir)/"molecule.xyz"

    if molecule_file.exists():
        src = molecule_file
        dst = os.path.join(freq_dir, "molecule.xyz")
        if os.path.isfile(src):
            subprocess.run(['cp', src, dst], check=True)
        elif os.path.isdir(src):
            subprocess.run(['cp', '-r', src, dst], check=True)
    else:
        print(f"molecule.xyz not found in {dir}. Cannot set up frequency calculation.")
        return

    if Freq_file_dir is None:
        Freq_file_dir=freq_file_dir
    
    if Freq_file_dir and os.path.exists(Freq_file_dir):
            for item in os.listdir(Freq_file_dir):
                src = os.path.join(Freq_file_dir, item)
                dst = os.path.join(freq_dir, item)
                if os.path.isfile(src):
                    subprocess.run(['cp', src, dst], check=True)
                elif os.path.isdir(src):
                    subprocess.run(['cp', '-r', src, dst], check=True)

            subprocess.run(['sbatch', 'run.sh'], cwd=freq_dir, check=True)

base_path='/home/paraspb/Atmospheric/Alkane_Oxidation_Process/Automated_Data/isoPentane/Iteration-2/'
# base_path='/home/paraspb/Atmospheric/Atmospheric-Reactions/codes/main/Pentane-test/Iteration-1/'
log_path = Path(base_path) / "freq_setup_log.txt"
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
                dir_path=Path(dir).parents[1]/"Rxn_3/Rxn_31s" 
                sp_exist, sp_dir=validate_CCSDT(dir_path)
                if sp_exist:
                    reactant_dir=Path(sp_dir)/"Reactant"
                    ts_dir=Path(sp_dir)/"TS"

                    if reactant_dir.exists():
                        set_up_freq(reactant_dir, Freq_file_dir=freq_file_dir_IS, log_path=log_path)
                    else:
                        print(f"Reactant directory not found in {sp_dir}")

                    if ts_dir.exists():
                        set_up_freq(ts_dir, Freq_file_dir=freq_file_dir_IS, log_path=log_path)
                    else:
                        print(f"TS directory not found in {sp_dir}")
                else:
                    print(f"SP directory not found for {dir_path}. Cannot set up frequency calculations.")


            elif RDS=='NO2 abs (Trip)':
                dir_path=Path(dir).parents[1]/"Rxn_3/Rxn_31" 
                sp_exist, sp_dir=validate_CCSDT(dir_path)
                if sp_exist:
                    reactant_dir=Path(sp_dir)/"Reactant"
                    ts_dir=Path(sp_dir)/"TS"

                    if reactant_dir.exists():
                        set_up_freq(reactant_dir, log_path=log_path)
                    else:
                        print(f"Reactant directory not found in {sp_dir}")

                    if ts_dir.exists():
                        set_up_freq(ts_dir, log_path=log_path)
                    else:
                        print(f"TS directory not found in {sp_dir}")
                else:
                    print(f"SP directory not found for {dir_path}. Cannot set up frequency calculations.")
            
            elif RDS=='1,5 H shift':
                dir_path=Path(dir)
                sp_exist, sp_dir=validate_CCSDT(dir_path)
                if sp_exist:
                    reactant_dir=Path(sp_dir)/"Reactant"
                    ts_dir=Path(sp_dir)/"TS"

                    if reactant_dir.exists():
                        set_up_freq(reactant_dir, log_path=log_path)
                    else:
                        print(f"Reactant directory not found in {sp_dir}")

                    if ts_dir.exists():
                        set_up_freq(ts_dir, log_path=log_path)
                    else:
                        print(f"TS directory not found in {sp_dir}")
                else:
                    print(f"SP directory not found for {dir_path}. Cannot set up frequency calculations.")
            
            elif RDS=='H extraction':
                dir_path=Path(dir)
                sp_exist, sp_dir=validate_CCSDT(dir_path)
                if sp_exist:
                    reactant_dir=Path(sp_dir)/"Reactant"
                    ts_dir=Path(sp_dir)/"TS"

                    if reactant_dir.exists():
                        set_up_freq(reactant_dir, Freq_file_dir=freq_file_dir_IS, log_path=log_path)
                    else:
                        print(f"Reactant directory not found in {sp_dir}")

                    if ts_dir.exists():
                        set_up_freq(ts_dir, Freq_file_dir=freq_file_dir_IS, log_path=log_path)
                    else:
                        print(f"TS directory not found in {sp_dir}")
                else:
                    print(f"SP directory not found for {dir_path}. Cannot set up frequency calculations.")
        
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
            RDS=getattr(product,'rds') if hasattr(product, 'rds') else None

            if RDS=='unimol Disso':
                dir_path=Path(dir)
                sp_exist, sp_dir=validate_CCSDT(dir_path, string_file=f'stringfile.xyz000{matched_i}')
                if sp_exist:
                    reactant_dir=Path(sp_dir)/"Reactant"
                    ts_dir=Path(sp_dir)/"TS"

                    if reactant_dir.exists():
                        set_up_freq(reactant_dir, log_path=log_path)
                    else:
                        print(f"Reactant directory not found in {sp_dir}")

                    if ts_dir.exists():
                        set_up_freq(ts_dir, log_path=log_path)
                    else:
                        print(f"TS directory not found in {sp_dir}")
                else:
                    print(f"SP directory not found for {dir_path}. Cannot set up frequency calculations.")
            
            elif RDS=='NO2 abs (Sing)':
                dir_path=Path(dir).parents[1]/"Rxn_3/Rxn_31s" 
                sp_exist, sp_dir=validate_CCSDT(dir_path)
                if sp_exist:
                    reactant_dir=Path(sp_dir)/"Reactant"
                    ts_dir=Path(sp_dir)/"TS"

                    if reactant_dir.exists():
                        set_up_freq(reactant_dir, Freq_file_dir=freq_file_dir_IS, log_path=log_path)
                    else:
                        print(f"Reactant directory not found in {sp_dir}")

                    if ts_dir.exists():
                        set_up_freq(ts_dir, Freq_file_dir=freq_file_dir_IS, log_path=log_path)
                    else:
                        print(f"TS directory not found in {sp_dir}")
                else:
                    print(f"SP directory not found for {dir_path}. Cannot set up frequency calculations.")
            elif RDS=='NO2 abs (Trip)':
                dir_path=Path(dir).parents[1]/"Rxn_3/Rxn_31" 
                sp_exist, sp_dir=validate_CCSDT(dir_path)
                if sp_exist:
                    reactant_dir=Path(sp_dir)/"Reactant"
                    ts_dir=Path(sp_dir)/"TS"

                    if reactant_dir.exists():
                        set_up_freq(reactant_dir, log_path=log_path)
                    else:
                        print(f"Reactant directory not found in {sp_dir}")

                    if ts_dir.exists():
                        set_up_freq(ts_dir, log_path=log_path)
                    else:
                        print(f"TS directory not found in {sp_dir}")
                else:
                    print(f"SP directory not found for {dir_path}. Cannot set up frequency calculations.")



# base_path='/home/paraspb/Atmospheric/Alkane_Oxidation_Process/Automated_Data/isoPentane/Iteration-3/Reactant_R2_39'
# log_path = Path(base_path) / "ccsd_ALL_setup_log.txt"    

# for dir,  _, filenames  in os.walk(base_path):
#     # log_path = Path(base_path) / "ccsd_ALL_setup_log.txt"
#     current_dir_name = os.path.basename(dir)
#     # print(filenames)
#     if current_dir_name not in {"Rxn_41", "Rxn_42", "Rxn_43", "Rxn_31s", "Rxn_31"}:
#         continue


#     pattern1= 'stringfile.xyz0001'
#     pattern2= 'stringfile.xyz0002'

#     # if current_dir_name in {'Rxn_41'}:
#     #     dir_path=Path(dir)
#     #     for file in filenames:
#     #         if fnmatch.fnmatch(file, 'stringfile.xyz0001'):
#     #             set_up_CCSDT(dir_path, spin=2, log_path=log_path, ccsd_file_dir=CCSD_IS_dir)
#     #             break
#     #   if current_dir_name in {'Rxn_43'}:
#     #     dir_path=Path(dir)
#     #     for file in filenames:
#     #         if fnmatch.fnmatch(file, 'stringfile.xyz0001'):
#     #             set_up_CCSDT(dir_path, spin=2, log_path=log_path)
#     #             break
#     # if current_dir_name == 'Rxn_42':
#     #     dir_path=Path(dir)
#     #     for file in filenames:
#     #         if fnmatch.fnmatch(file, 'stringfile.xyz0001'):
#     #             set_up_CCSDT(dir_path, spin=2, string_file=f'stringfile.xyz0001', log_path=log_path)
#     #         elif fnmatch.fnmatch(file, 'stringfile.xyz0002'):
#     #             set_up_CCSDT(dir_path, spin=2, string_file=f'stringfile.xyz0002', log_path=log_path)
#     if current_dir_name in {'Rxn_31s'}:
#         prod_dirs={Path(dir).parents[1]/"Rxn_4/Rxn_41", Path(dir).parents[1]/"Rxn_4/Rxn_43", Path(dir).parents[1]/"Rxn_4/Rxn_42"}
#         if any(prod_dir.exists() for prod_dir in prod_dirs):
#             dir_path=Path(dir)
#             for file in filenames:
#                 if fnmatch.fnmatch(file, 'stringfile.xyz0001'):
#                     set_up_CCSDT(dir_path, spin=1, log_path=log_path, ccsd_file_dir=CCSD_IS_dir)
#                     break
#     # if current_dir_name in {'Rxn_31'}:
#     #     prod_dirs={Path(dir).parents[1]/"Rxn_4/Rxn_41", Path(dir).parents[1]/"Rxn_4/Rxn_43", Path(dir).parents[1]/"Rxn_4/Rxn_42"}
#     #     if any(prod_dir.exists() for prod_dir in prod_dirs):
#     #         dir_path=Path(dir)
#     #         for file in filenames:
#     #             if fnmatch.fnmatch(file, 'stringfile.xyz0001'):
#     #                 set_up_CCSDT(dir_path, spin=3, log_path=log_path)
#     #                 break