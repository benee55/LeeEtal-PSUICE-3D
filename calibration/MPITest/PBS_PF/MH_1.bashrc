#!/bin/bash
for args in `seq 1 100`; 
do
	qsub MH_1.sh -v args=$args
done

