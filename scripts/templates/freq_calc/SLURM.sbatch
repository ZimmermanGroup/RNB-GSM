#!/bin/bash
#SBATCH --array=1-10
#SBATCH --job-name=Freq
#SBATCH --time=3-00:00:00
#SBATCH --nodes=1 --ntasks=4
#SBATCH -o output -e error -p zimIntel

source /home/paulzim/qchem/qchem_dec_24/paul.set.local0
module load intel/oneapi/mkl/2021.1.1

item=$SLURM_ARRAY_TASK_ID
ID=`printf "%0*d\n" 2 ${item}`
name=`ls q$ID*.inp`
name_out=`echo $name | cut -d'.' -f2`

export OMP_NUM_THREADS=1

qchem -nt 4 $name $ID.$name_out.out 

