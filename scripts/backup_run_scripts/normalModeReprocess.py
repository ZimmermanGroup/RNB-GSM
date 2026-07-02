from pathlib import Path
import shutil
import sys
import re
import os
import math
from os import listdir
import numpy as np

h  = 6.62607015e-34      # J·s
kB = 1.380649e-23        # J/K
c  = 2.99792458e10       # cm/s
T  = 298.15              # K
Na = 6.02214076e23       # mol^-1
R  = kB * Na             # J/(mol·K)

# Conversion
hartree_to_kcal = 627.5095
J_to_kcal = 1.0 / 4184.0


def enthalpyTS(path):
    out_file_path = Path(path) / "TS" / "freq"/'01.inp.out'
    directory = Path(path) / "TS" / "freq"

    if not out_file_path.exists():
        return 0
    
    files_dir = listdir(directory)

    files_list = []

    for names in files_dir:
        if names.endswith(".out"):
            files_list.append(names)

    new_files_list = sorted(files_list)
    print(new_files_list)

    freqlimit = 50                # Set the Frequency Limit (usually kept at 50 cm-1)
    temp=298.15                   # See entropycorrectTShighTpy for higher temperature

    for item in new_files_list:
        item_name = str(item)
        #out_file = open(item_name)
        with open(out_file_path, 'r', encoding='utf-8', errors='ignore') as out_file:
            read_text = out_file.read()
        if "Have a nice day" in read_text:
        # print("found")
        # print(type(read_text))
            text_list = read_text.split("\n")
            start_index = text_list.index("[FREQ]")
            end_index = text_list.index("[FR-COORD]")
            
            fr_list = text_list[start_index+1:end_index]
            freq_list = []
            for freq in fr_list:
                newfreq = freq.strip()
                freq_list.append(float(newfreq))
            
            freq_array = []
            for freq in freq_list:
                if freq < freqlimit and freq>0:
                    freq_array.append(freqlimit)
                elif freq > freqlimit and freq>0:
                    freq_array.append(freq)
            
            # Formula for Vibrational Entropy of Polyatomic Molecules' TS
            # S_v = R[Sum((hv_i/kbT)/(e^(hv_i/kbT) - 1) - ln(1 - e^(-hv_i/kbT))) for i in 3N-7 vibrational modes (excluding the mode along TS)]

            H_vib = 0
            for freq in freq_array:
                nu_Hz = freq * c                          # convert to Hz (actually nu*c gives s^-1)
                x = h * nu_Hz / (kB * T)               # dimensionless
                
                # ZPE contribution
                zpe_i = 0.5 * h * nu_Hz
                
                # Thermal vibrational contribution
                thermal_i = h * nu_Hz / (np.exp(x) - 1.0)
                
                # Total vibrational enthalpy for this mode
                H_vib += (zpe_i + thermal_i)
            
            # Convert to per-mole (J/mol)
            H_vib_mol = H_vib * Na
            
            # Translational: 3/2 RT
            H_trans = 1.5 * R * T
            
            # Rotational: 3/2 RT (nonlinear)
            H_rot = 1.5 * R * T
            
            # pV = RT
            H_pV = R * T
            
            # Total enthalpy correction (J/mol)
            H_corr_total = H_vib_mol + H_trans + H_rot + H_pV
            
            # Convert to kcal/mol
            H_corr_kcal = H_corr_total * J_to_kcal

            return H_corr_kcal

def enthalpyReactant(path):
    out_file_path = Path(path) / "Reactant" / "freq"/'01.inp.out'
    directory = Path(path) / "Reactant" / "freq"

    if not out_file_path.exists():
        return 0
    files_dir = listdir(directory)

    files_list = []

    for names in files_dir:
        if names.endswith(".out"):
            files_list.append(names)

    new_files_list = sorted(files_list)
    # print(new_files_list)

    freqlimit = 50                # Set the Frequency Limit (usually kept at 50 cm-1)
    temp=298.15                   # See entropycorrecthighTpy for higher temperature

    for item in new_files_list:
        item_name = str(item)
        out_file = open(out_file_path, 'r', encoding='utf-8', errors='ignore')
        read_text = out_file.read()
        if "Have a nice day" in read_text:
        # print("found")
        # print(type(read_text))
            text_list = read_text.split("\n")
            # index = 0
            # isotope_index = 0
            # for text in text_list:
            #     if " STANDARD THERMODYNAMIC QUANTITIES AT   298.15 K  AND     1.00 ATM" in text:      # Change the Temperature here accordingly &
            #         isotope_index = index                                                             # Don't mess up the spaces
            #         # print("found")
            #     index += 1
            # #print(isotope_index)
            # new_index = 0
            # for text in text_list[isotope_index:]:
            #     if "Translational Entropy" in text:
            #         trans_index = new_index + isotope_index
            #     if "Rotational Entropy" in text:
            #         rot_index = new_index + isotope_index
            #     new_index += 1
            # #print(trans_index,rot_index)
            # trans_entropy_str = str(text_list[trans_index:(trans_index+1)])
            # rot_entropy_str = str(text_list[rot_index:(rot_index+1)])
            # trans_list = trans_entropy_str.split()
            # rot_list = rot_entropy_str.split()
            # trans_entropy = float(trans_list[3])
            # rot_entropy = float(rot_list[3])
            #print(trans_entropy, rot_entropy)
        
            start_index = text_list.index("[FREQ]")
            end_index = text_list.index("[FR-COORD]")
            
            fr_list = text_list[start_index+1:end_index]
            freq_list = []
            for freq in fr_list:
                newfreq = freq.strip()
                freq_list.append(float(newfreq))
            
            freq_array = []
            for freq in freq_list:
                if freq < freqlimit:
                    freq_array.append(freqlimit)
                elif freq > freqlimit:
                    freq_array.append(freq)
            
            # Formula for Vibrational Entropy of Polyatomic Molecules
            # S_v = R[Sum((hv_i/kbT)/(e^(hv_i/kbT) - 1) - ln(1 - e^(-hv_i/kbT))) for i in 3N-6 vibrational modes]

            H_vib = 0
            for freq in freq_array:
                nu_Hz = freq * c                          # convert to Hz (actually nu*c gives s^-1)
                x = h * nu_Hz / (kB * T)               # dimensionless
                
                # ZPE contribution
                zpe_i = 0.5 * h * nu_Hz
                
                # Thermal vibrational contribution
                thermal_i = h * nu_Hz / (np.exp(x) - 1.0)
                
                # Total vibrational enthalpy for this mode
                H_vib += (zpe_i + thermal_i)
            
            # Convert to per-mole (J/mol)
            H_vib_mol = H_vib * Na
            
            # Translational: 3/2 RTf
            H_trans = 1.5 * R * T
            
            # Rotational: 3/2 RT (nonlinear)
            H_rot = 1.5 * R * T
            
            # pV = RT
            H_pV = R * T
            
            # Total enthalpy correction (J/mol)
            H_corr_total = H_vib_mol + H_trans + H_rot + H_pV
            
            # Convert to kcal/mol
            H_corr_kcal = H_corr_total * J_to_kcal

            return H_corr_kcal

        

    #         entropycorr.write("   ")
    #         entropycorr.write(item_name)
    #         entropycorr.write("       ")
    #         entropycorr.write(str(corr_total_entropy))
    #         entropycorr.write("\n")

    # print("Entropy corrected successfully !! Open Vib_Entropy_CorrectionTShighT.txt to get the corrected values")