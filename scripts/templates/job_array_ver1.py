#!/usr/bin/env python3
# This script is submitted directly to `sbatch` (see Initial_setup.py /
# Iteration_setup.py), so the shebang above picks the interpreter. It relies
# on `python3` resolving to the pixi environment's interpreter, which is
# true as long as the submitting shell has the pixi env active (e.g. run
# Initial_setup.py / Iteration_setup.py from inside `pixi shell`, or via
# `pixi run -e gsm python ...` — sbatch inherits the submitting shell's environment
# by default).
#SBATCH -p your_partition --job-name=gsm_array   # EDIT: your cluster partition/QOS
#SBATCH -c8                                      # EDIT: cores per task
#SBATCH --time=1-00:00:00                        # EDIT: walltime
#SBATCH --output=job.out
#SBATCH --error=job.err
#SBATCH --array=0

import os
from atmospheric_reactions.Reaction_Class_CPP import Reaction
from atmospheric_reactions.MoleculeClass import Molecule
from atmospheric_reactions.prepareReactant import prepareReactant
import sys

from pathlib import Path
from rdkit import Chem
import pickle
import subprocess

import re
# -e scratch/pystring_%a/se_xtb_error.txt
# os.system('module load qchem')

# Get the current working directory
current_directory = Path.cwd()
print(current_directory)


# Convert the current directory to a string (since it's a Path object)
current_directory_str = str(current_directory)

# Define the regex pattern to match all integers (one or more digits) within the directory name
pattern = r'\d+'

# Find all matches of the pattern in the current directory string
# matches = re.findall(pattern, current_directory_str)

# if matches:
#     integers_in_directory = matches
#     print(f"The integers in the directory name are: {integers_in_directory}")
# else:
#     print("No integers found in the directory name.")

# reaction_type=int(matches[-1])
# indexOfAttack=int(matches[0])

indexOfAttack=int(sys.argv[1])
reaction_type=int(sys.argv[2])
smile = sys.argv[3]
print(f"Reaction_type: {reaction_type} IndexOfAttack: {indexOfAttack}")

alkane=Chem.AddHs(Chem.MolFromSmiles(smile))
alkane=Molecule(alkane)
print(Chem.MolToSmiles(alkane.molecule))

print("REACTION INITIATED !!")
reaction=Reaction(reaction=reaction_type, molecule=alkane.molecule, index=indexOfAttack)
reaction.perform()
# if reaction_type==41 or reaction_type==42:
    
#     product=Molecule(prepareReactant('grown_string_000.xyz')[0])
#     product.appendParent(molecule=alkane)

#     with open(f'product_{reaction_type}.pickle', 'wb') as f:
#         pickle.dump(product, f)










