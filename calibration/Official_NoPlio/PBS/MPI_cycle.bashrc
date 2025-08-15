#!/bin/bash

ens=1007
niter=45

for args in `seq 1 11`;
do
    if [ "${args}" -eq "1" ]; then
        two=$(qsub MPI_cycle.PBS -v "args=$args $ens $niter")
    else
        two=$(qsub -W depend=afterany:$one MPI_cycle.PBS -v "args=$args $ens $niter")
    fi
    echo $two
    echo $args $ens $niter
    for stage in `seq 2 3`;
    do
          three=$(qsub -W depend=afterany:$two MPI_cycle_Additional.PBS -v "args=$args $ens $niter $stage")
          echo $three
          echo $args $ens $niter $stage
          two=$three
    done
    one=$two
done
