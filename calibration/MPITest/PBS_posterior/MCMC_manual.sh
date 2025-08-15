#!/bin/bash

#PBS -l select=1:ncpus=1
#PBS -N MCMC_test
#PBS -A UPSU0024
#PBS -l walltime=03:00:00
#PBS -l pmem=10GB
#PBS -j oe
#PBS -q regular

cd /glade/u/home/bslee/work/LeeEtal-PSUICE-3D/calibration/MPITest/run_posterior
echo " "
echo " "
echo "Job started on `hostname` at `date`"

module load R/3.3.2
R --no-save --slave --args $args < run_MCMC_manual.R
