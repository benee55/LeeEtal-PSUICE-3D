#!/bin/bash

ens=71
niter=20
one=$(qsub MPI_cycle.PBS -v "args=1 $ens $niter")
echo $one 
for args in `seq 2 11`;
do
      two=$(qsub -W depend=afterany:$one MPI_cycle.PBS -v "args=$args $ens $niter")
      echo $two 
      one=$two
done
