#!/bin/bash
for args in `seq 1 36`;
do
    qsub Additional.PBS -v "args=$args"
    echo $args
done
