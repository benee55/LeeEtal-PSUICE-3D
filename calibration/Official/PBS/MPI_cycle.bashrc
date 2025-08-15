#!/bin/bash

ens=1007
niter=45
source=1

for args in `seq 2 11`;
do
    if [ "${args}" -eq "2" ]; then
        two=$(qsub MPI_cycle.PBS -v "args=$args $ens $niter $source")
    else
        two=$(qsub -W depend=afterany:$one MPI_cycle.PBS -v "args=$args $ens $niter $source")
    fi
    echo $two
    echo $args $ens $niter $source
    for stage in `seq 2 3`;
    do
          three=$(qsub -W depend=afterany:$two MPI_cycle_Additional.PBS -v "args=$args $ens $niter $stage $source")
          echo $three
          echo $args $ens $niter $stage $source
          two=$three
    done
    one=$two
done
