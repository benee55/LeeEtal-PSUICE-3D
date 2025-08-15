#!/bin/bash

#PBS -l select=2:ncpus=36:mpiprocs=36
#PBS -N OAT
#PBS -A UPSU0024
#PBS -l walltime=01:00:00
#PBS -l pmem=1GB
#PBS -j oe
#PBS -q economy

cd ~/work/LeeEtal-PSUICE-3D/calibration/MPITest/run_ParTest
echo " "
echo " "
echo "Job started on `hostname` at `date`"
export TMPDIR=/glade/scratch/$USER/temp
mkdir -p $TMPDIR

module load R/3.3.2
module load openmpi
mpirun -n 1 Rscript  run_One.R  $args 
echo "Job ended on `hostname` at `date`"
