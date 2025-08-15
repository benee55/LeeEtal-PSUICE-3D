#!/bin/bash
for args in `seq 1 100`; 
do
	qsub TestModel_7.sh -v args=$args
done

