#!/bin/bash
for args in `seq 1 100`; 
do
	qsub TestModel_2.sh -v args=$args
done

