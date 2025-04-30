import sys
import os
import numpy as np


def getDeltaE(path):
    with open(path,'r') as f:
        flines = f.readlines()
    nlines = len(flines)
    natoms = int(flines[0])
    nmol = nlines/(natoms + 2)
    energies = np.zeros(int(nmol))
    for i in range(int(nmol)):
        energies[i] = float(flines[i * (natoms+2) + 1])
    eMax = max(energies)
    elast = energies[-1]
    # out = inp.split("/")[-1]
    # with open(prefix + out + '.ene','w') as f:
    #     f.write(str(esave) + "\n" + str(elast) + "\n")
    return elast

def getEa(path):
    with open(path,'r') as f:
        flines = f.readlines()
    nlines = len(flines)
    natoms = int(flines[0])
    nmol = nlines/(natoms + 2)
    energies = np.zeros(int(nmol))
    for i in range(int(nmol)):
        energies[i] = float(flines[i * (natoms+2) + 1])
    eMax = max(energies)
    elast = energies[-1]
    # out = inp.split("/")[-1]
    # with open(prefix + out + '.ene','w') as f:
    #     f.write(str(esave) + "\n" + str(elast) + "\n")
    return eMax

if __name__ == "__main__":
    path="/home/paraspb/Atmospheric/Atmospheric-Reactions/codes/main/Pentane-test/Iteration-1/Attack_index_1/Rxn_3/Rxn_31/stringfile.xyz0001"
    tsEnergy=getEa(path)
    deltaE=getDeltaE(path)

    print(f"deltaE: {deltaE}, tsE: {tsEnergy}")