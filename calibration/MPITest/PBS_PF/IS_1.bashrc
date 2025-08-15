#!/bin/bash
for args in `seq 1 100`; 
do
	qsub IS_1.sh -v args=$args
done

