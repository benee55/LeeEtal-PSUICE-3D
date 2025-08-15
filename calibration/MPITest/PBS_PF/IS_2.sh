#!/bin/bash

#PBS -l select=1:ncpus=1
#PBS -N IS_2
#PBS -A UPSU0024
#PBS -l walltime=00:20:00
#PBS -l pmem=10GB
#PBS -j oe
#PBS -q shared

cd /glade/u/home/bslee/work/LeeEtal-PSUICE-3D/calibration/MPITest/run_PF
echo " "
echo " "
echo "Job started on `hostname` at `date`"

module load R/3.3.2
R --no-save --slave --args $args < IS_2.R
echo "Job ended on `hostname` at `date`"
