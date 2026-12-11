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

# The gsm program comes from molecularGSM
# (https://github.com/ZimmermanGroup/molecularGSM), built with Q-Chem support
# by `pixi run -e gsm build-gsm`. The setup scripts replace the placeholder on
# the gsm line below with its full path (or with config.toml's
# `gsm_executable`), so this job does not need the pixi environment active.

export QCSCRATCH=$SLURM_LOCAL_SCRATCH
export OMP_NUM_THREADS=1

__GSM_EXECUTABLE__ $item 14 > scratch/paragsm$ID

rm $QCSCRATCH
