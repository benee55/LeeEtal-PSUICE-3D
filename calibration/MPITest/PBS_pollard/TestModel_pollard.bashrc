#!/bin/bash
for args in `seq 1 11`; 
do
	qsub TestModel_pollard.sh -v args=$args
done

