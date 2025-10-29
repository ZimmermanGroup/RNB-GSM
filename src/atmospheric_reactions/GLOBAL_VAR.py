import rdkit.Chem as Chem
from rdkit.Chem import AllChem
from rdkit.Chem import Draw


## Reaction Types

REACTION_1=1
REACTION_2=2
REACTION_3a=31
REACTION_3s=311
REACTION_3b=32
REACTION_3c=33
REACTION_4a=41
REACTION_4b=42
REACTION_4c=43

# MULTIPLICITY
SINGLET=1
DOUBLET=2
TRIPLET=3

#Oxidents
CLORINE=Chem.MolFromSmiles('[Cl]')
O2=Chem.MolFromSmiles("O=O")
O2_rad=Chem.MolFromSmiles("O[O]")
NO=Chem.MolFromSmiles("O=N")
no=Chem.MolFromSmiles("N=O")
O=Chem.MolFromSmiles("[O]")
HO2=Chem.MolFromSmiles("O[O]")
OH=Chem.AddHs(Chem.MolFromSmiles("[OH]"))

DISTANCE_1=2.5
DISTANCE_2=3
DISTANCE_3a=2.8
DISTANCE_3s=2.5
DISTANCE_3b=2.3
DISTANCE_3c=3
DISTANCE_4a=3.8
img=Draw.MolToImage(OH)
img.show()