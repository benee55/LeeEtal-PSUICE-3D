#!/bin/bash

ens=1006
niter=50

for args in `seq 1 15`;
do
    if [ "${args}" -eq "1" ]; then
        #two=$(qsub MPI_cycle.PBS -v "args=$args $ens $niter")
        echo $args $ens $niter
    else
        #two=$(qsub -W depend=afterok:$one MPI_cycle.PBS -v "args=$args $ens $niter")
        echo $args $ens $niter
    fi
    #echo $two
    for stage in `seq 2 3`;
    do
          #three=$(qsub -W depend=afterany:$two MPI_cycle_Additional.PBS -v "args=$args $ens $niter $stage")
          #echo $three
          #two=$three
          echo $args $ens $niter $stage
    done
    #one=$two
done
