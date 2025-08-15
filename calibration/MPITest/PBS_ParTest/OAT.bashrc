#!/bin/bash
for args in `seq 1 11`;
do
        qsub OAT.sh -v args=$args
done
