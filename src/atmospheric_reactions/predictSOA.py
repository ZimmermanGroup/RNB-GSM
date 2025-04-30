import rdkit 
from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit.Chem import Descriptors
import os
import subprocess
from matplotlib import pyplot as plt
from rdkit.Chem import Draw
from matplotlib.offsetbox import OffsetImage, AnnotationBbox
from rdkit.Chem import Draw
import matplotlib
matplotlib.use('Agg')

import numpy as np
import pandas as pd
import pickle
import itertools

def predictSOA(smile, startTemp, EndTemp, folPath, step=0.6):
    algoPath="/home/paraspb/GitTest/chemprop_VP/data"
    mol=Chem.AddHs(Chem.MolFromSmiles(smile))
    mass=Descriptors.ExactMolWt(mol)*1e-6
    activity=1
    gasConstant=8.20573660809596e-5
    C_OA=1*1e-6

    # Define the temperature range
    temperatures = np.arange(startTemp, EndTemp, step)+273.5

    # Open a new CSV file and write the header
    
    inputFile=os.path.join(algoPath,'input.csv')
    with open(inputFile, 'w') as file:
        file.write('smiles,T(K)\n')
        
        # Iterate over the temperature range and write predictions
        for temp in temperatures:  # Replace with actual prediction function
            file.write(f'{smile},{temp}\n')
    
    sh_file_path = os.path.join(algoPath, '../ensemble_predict.sh')  # Update with your .sh file name
    try:
        subprocess.run(['bash', sh_file_path], check=True)

    except subprocess.CalledProcessError as e:
        print(f"An error occurred while copying: {e}")


    # Read output CSV file and save the last column of each line as a list
    outputFile = os.path.join(algoPath, 'output.csv')  # Update with your CSV file name
    df = pd.read_csv(outputFile)
    lnPressure = df.iloc[:, -1].tolist()
    print(len(lnPressure))
    lnPressure = np.array(lnPressure)

    vapPress=np.exp(lnPressure)*9.86923e-6
    # print((vapPress))
    print(len(temperatures))

    eeta=[]
    for i in range(len(temperatures)):
        Cstar=(activity*vapPress[i]*mass)/(gasConstant*temperatures[i])
        eta=1/(1+(Cstar/C_OA))
        # print(eta)
        eeta.append(eta)
    print(len(eeta))

    fig, ax = plt.subplots(figsize=(10, 6))
    formula = Chem.rdMolDescriptors.CalcMolFormula(mol)
    ax.scatter(temperatures-273.5, eeta,label=formula,s=5)
    ax.set_xlabel('Temperature (C)')
    ax.set_ylabel('\u03B6')
    ax.set_title('Zeta vs Temperature')
    ax.legend()
    ax.grid(True)

    # mol = Chem.MolFromSmiles(smile)
    img = Draw.MolsToGridImage(mols=[mol],molsPerRow=1, subImgSize=(200,200))
    img.save(folPath+'/molecule.png')

    figPath=os.path.join(folPath,'eeta.png')
    fig.savefig(figPath)
    plt.close(fig)

def predictSOAList(smileList, startTemp, EndTemp, folPath, step=0.5):
    algoPath="/home/paraspb/GitTest/chemprop_VP/data"
    activity=1
    gasConstant=8.20573660809596e-5
    C_OA=2*1e-6

    # Define the temperature range
    temperatures = np.arange(startTemp, EndTemp, step)+273.5

    # # Open a new CSV file and write the header
    # inputFile=os.path.join(algoPath,'input.csv')
    # with open(inputFile, 'w') as file:
    #     file.write('smiles,T(K)\n')
        
    #     # Iterate over the list of SMILES strings and the temperature range
    #     for smile in smileList:
    #         mol=Chem.AddHs(Chem.MolFromSmiles(smile))
    #         for temp in temperatures:
    #             file.write(f'{smile},{temp}\n')
        
    # sh_file_path = os.path.join(algoPath, '../ensemble_predict.sh')  # Update with your .sh file name
    # try:
    #     subprocess.run(['bash', sh_file_path], check=True)

    # except subprocess.CalledProcessError as e:
    #     print(f"An error occurred while copying: {e}")


    # Read output CSV file and save the last column of each line as a list
    outputFile = os.path.join(algoPath, 'output.csv')  # Update with your CSV file name
    df = pd.read_csv(outputFile)
    lnPressure = df.iloc[:, -1].tolist()
    print(len(lnPressure))
    lnPressure = np.array(lnPressure)

    vapPress=np.exp(lnPressure)*9.86923e-6
    # print((vapPress))
    print(len(temperatures))
    j=0
    all_eeta=[]
    all_cstar=[]
    
    for smile in smileList:
        mass=Descriptors.ExactMolWt(Chem.AddHs(Chem.MolFromSmiles(smile)))*1e-6

        eeta=[]
        CstarList=[]
        for i in range(j, j + len(temperatures)):
            Cstar=(activity*vapPress[i]*mass)/(gasConstant*temperatures[i - j])
            eta=1/(1+(Cstar/C_OA))
            eeta.append(eta)
            CstarList.append(Cstar)
        j += len(temperatures)
        all_eeta.append(eeta)
        all_cstar.append(CstarList)
        
        
    markers = itertools.cycle(('o', 's', 'D', '^', 'v', '<', '>', 'p', '*', 'h', 'H', '+', 'x', 'd', '|', '_'))
    fig, ax = plt.subplots(figsize=(10, 6))
    for i in range(len(all_eeta)):
        mol = Chem.MolFromSmiles(smileList[i])
        formula = Chem.rdMolDescriptors.CalcMolFormula(mol)
        marker = next(markers)
        ax.scatter(temperatures-273.5, np.array(all_eeta[i]), label=formula+f' {i+1}',s=10,marker=marker)
    
    # ax.scatter(temperatures-273.5, label='eeta vs Temperature',marker=marker)
    ax.set_xlabel('Temperature (C)',fontsize=14)
    ax.set_ylabel('\u03B6',fontsize=18)
    ax.set_title('Zeta vs Temperature',fontsize=14)
    ax.legend()
    ax.grid(True)

    fig2, ax2 = plt.subplots(figsize=(10, 6))
    for i in range(1,len(all_cstar)):
        mol = Chem.MolFromSmiles(smileList[i])
        formula = Chem.rdMolDescriptors.CalcMolFormula(mol)
        marker = next(markers)
        ax2.scatter(temperatures-273.5, np.array(all_cstar[i]), label=formula+f' {i+1}',s=10,marker=marker)
    ax2.set_xlabel('Temperature (C)',fontsize=14)
    ax2.set_ylabel('C*',fontsize=18)
    ax2.ticklabel_format(axis='y', style='sci', scilimits=(0, 0))
    ax2.set_title('Cstar vs Temperature',fontsize=14)
    ax2.legend()
    ax2.grid(True)


    # mol = Chem.MolFromSmiles(smile)
    img = Draw.MolsToGridImage(mols=[Chem.AddHs(Chem.MolFromSmiles(smile)) for smile in smileList],molsPerRow=3, subImgSize=(200,200),legends=[f'{i+1}' for i in range(len(smileList))])
    img.save(folPath+'/molecule_list.png')

    figPath=os.path.join(folPath,'eeta_all.png')
    figPath2=os.path.join(folPath,'Cstar.png')
    fig.savefig(figPath)
    fig2.savefig(figPath2)
    plt.close(fig)

if __name__ == "__main__":
    path="/home/paraspb/Atmospheric/Atmospheric-Reactions/codes/SOAFormation"
    # file0="product_3rdIter.pickle"
    # filepath0=os.path.join(path,file0)
    # with open(filepath0,'rb') as f:
    #     parent = pickle.load(f)

    # smile=Chem.MolToSmiles(parent.molecule)

    # predictSOA(smile,-40,0,folPath=path)

    products=[]
    for root, dirs, files in os.walk(path):
        for filename in files:
            if filename.endswith('.pickle'):
                filepath0=os.path.join(root, filename)
                with open(filepath0,'rb') as f:
                    parent = pickle.load(f)
                    products.append(parent)

    smileList=[Chem.MolToSmiles(parent.molecule) for parent in products]

    predictSOAList(smileList,-40,0,folPath=path)

