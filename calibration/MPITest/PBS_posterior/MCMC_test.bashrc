#!/bin/bash
for args in `seq 1 10`; 
do
	qsub MCMC_test.sh -v args=$args
done

