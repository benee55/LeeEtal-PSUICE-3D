#!/bin/bash


ens=71
niter=3

zero=$(qsub Initialize.PBS -v "args=$ens" )
echo $zero
echo $ens

for args in `seq 1 3`;
do
    if [ "${args}" -eq "1" ]; then
        two=$(qsub -W depend=afterany:$zero MPI_cycle.PBS -v "args=$args $ens $niter")
    else
        two=$(qsub -W depend=afterany:$one MPI_cycle.PBS -v "args=$args $ens $niter")
    fi
    echo $two
    echo $args $ens $niter
    one=$two
done
