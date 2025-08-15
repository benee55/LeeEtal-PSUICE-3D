#!/bin/bash
for args in `seq 1 1000`; 
do
	qsub TestModel_LHS.sh -v args=$args
done

