#!/bin/bash
ens=71
sd=2

#one=$(qsub PTest.PBS -v "args=1 $ens $sd")
#echo $one

for args in `seq 1 11`;
do
    if [ "${args}" -eq "1" ]; then
        two=$(qsub PTest.PBS -v "args=$args $ens $sd")
    else
        two=$(qsub -W depend=afterok:$one PTest.PBS -v "args=$args $ens $sd")
    fi
    echo $two
    for stage in `seq 2 5`;
    do
          three=$(qsub -W depend=afterany:$two PTest_Additional.PBS -v "args=$args $ens $sd $stage")
          echo $three
          two=$three
    done
    one=$two
done
