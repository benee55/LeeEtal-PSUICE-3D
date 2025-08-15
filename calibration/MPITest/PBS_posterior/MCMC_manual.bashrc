#!/bin/bash
for args in `seq 1 10`; 
do
	qsub MCMC_manual.sh -v args=$args
done

