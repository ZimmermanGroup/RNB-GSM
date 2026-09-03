#!/bin/bash
#
# SLURM template for a GSM (Growing String Method) job array.
#
# This is the repo's bundled DEFAULT. Copy it, fill in the EDIT-flagged
# lines below for your cluster, and point config.toml's `slurm_template` at
# your copy — see the README's "Step 0: Configure your setup" for details.
# The setup scripts (Initial_setup.py / Iteration_setup.py) render your
# edited copy into each Rxn_<type>/scratch/slurm.sbatch at run time,
# substituting the `source` placeholder below with config.toml's
# `qchem_env_setup_script`.

#SBATCH --array=1-2                   # EDIT: number of GSM tasks in this array
#SBATCH -N 1 --ntasks-per-node=14     # EDIT: nodes / cores per task
#SBATCH --time=3-00:00:00             # EDIT: walltime
#SBATCH -e ssm.qsh.err -o ssm.qsh.out
#SBATCH -A your_account               # EDIT: your cluster account/allocation
#SBATCH -p your_partition             # EDIT: your cluster partition/QOS
#SBATCH --job-name=gsm_run            # EDIT: a descriptive job name

item=$SLURM_ARRAY_TASK_ID
ID=`printf "%0*d\n" 4 ${item}`

hostname

# Q-Chem environment (module loads, license server, env vars, etc.) — set
# via config.toml's `qchem_env_setup_script`.
source __QCHEM_ENV_SETUP_SCRIPT__

# `gsm` comes from molecularGSM (https://github.com/ZimmermanGroup/molecularGSM),
# installed once with:
#   GSM_ENABLE_QCHEM=1 pixi global install --git https://github.com/ZimmermanGroup/molecularGSM.git
# That builds a portable gsm (conda-forge MKL/OpenBLAS, no HPC module
# needed) and puts it on PATH — replacing the old
# `module load intel/oneapi/mkl/2021.1.1` + checked-in ./gsm binary.

export QCSCRATCH=$SLURM_LOCAL_SCRATCH
export OMP_NUM_THREADS=1

gsm $item 14 > scratch/paragsm$ID

rm $QCSCRATCH
