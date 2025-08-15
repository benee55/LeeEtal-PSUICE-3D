#!/bin/bash

#PBS -l select=1:ncpus=36
#PBS -N TestModelRun
#PBS -A UPSU0024
#PBS -l walltime=12:00:00
#PBS -m abe
#PBS -M skl5261@psu.edu
#PBS -l pmem=10GB
#PBS -j oe
#PBS -q regular

cd /glade/u/home/bslee/work/LeeEtal-PSUICE-3D/calibration/MPITest/run_pollard
echo " "
echo " "
echo "Job started on `hostname` at `date`"

module load R/3.3.2
R --no-save --slave --args $args < TestModelRun_pollard.R
