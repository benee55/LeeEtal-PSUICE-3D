#!/bin/bash


ens=2015
niter=15

echo Cycle:0 Particles:$ens Initialize
zero=$(qsub Initialize.PBS -v "args=$ens" )
echo $zero

for args in `seq 1 3`;
do
	if [ "${args}" -eq "1" ]; then
        two=$(qsub -W depend=afterany:$zero Importance.PBS -v "args=$args $ens $niter")
    else
        two=$(qsub -W depend=afterany:$one Importance.PBS -v "args=$args $ens $niter")
    fi
    echo $two
    echo Cycle:$args Particles:$ens Importance Stage
	one=$two
    for stage in `seq 2 $niter`;
    do
    	two=$(qsub -W depend=afterany:$one Mutation.PBS -v "args=$args $ens $stage")
    	echo $two
    	echo Cycle:$args Particles:$ens Mutation Stage $stage
        one=$two
    done
done
