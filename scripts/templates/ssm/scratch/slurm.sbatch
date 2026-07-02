#!/bin/bash
#SBATCH --array=1-2
#SBATCH -N 1 --ntasks-per-node=14 --time=3-00:00:00
#SBATCH -e ssm.qsh.err -o ssm.qsh.out
#SBATCH -A zimmerman
#SBATCH -p zimIntel --job-name=2MPentane

item=$SLURM_ARRAY_TASK_ID
ID=`printf "%0*d\n" 4 ${item}`


hostname
source /home/paulzim/qchem/qchem_dec_24/paul.set.local0
module load intel/oneapi/mkl/2021.1.1

export QCSCRATCH=$SLURM_LOCAL_SCRATCH

export OMP_NUM_THREADS=1

./gsm $item 14 > scratch/paragsm$ID

rm $QCSCRATCH
