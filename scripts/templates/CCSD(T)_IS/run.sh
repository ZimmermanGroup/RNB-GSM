#!/bin/bash
#SBATCH -N 1
#SBATCH --ntasks-per-node 28
#SBATCH -t 3-00:00:00
#SBATCH -e log.err
#SBATCH -o log.out
#SBATCH -p zimIntel
#SBATCH -J CCSD(T)
#SBATCH --exclusive 
#SBATCH --mem=248GB
 
export SLURM_REMOTE_SCRATCH=$PWD/scratch


source /home/paulzim/qchem/qchem_dec_24/paul.set.local0
#qchem -save -nt 14 CoH.in0 CoH.out CoH_orbs
#cp -r $QCSCRATCH/CoH_orbs CoH_orbs

#/usr/bin/time -v
qchem  -nt 28 cc.inp cc.out 
