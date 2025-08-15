#!/bin/bash
for args in `seq 1 1000`; 
do
	qsub LHS_posterior.sh -v args=$args
done

