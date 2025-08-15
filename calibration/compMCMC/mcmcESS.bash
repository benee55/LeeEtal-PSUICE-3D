#!/bin/bash

for args in `seq 1 100`;
do
    if [ "${args}" -eq "1" ]; then
        two=$(qsub mcmcESS.PBS -v "args=$args")
    else
        two=$(qsub -W depend=afterany:$one mcmcESS.PBS -v "args=$args")
    fi
    echo $two
    echo $args
    one=$two
done
