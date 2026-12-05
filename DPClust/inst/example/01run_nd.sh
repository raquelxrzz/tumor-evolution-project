#!/bin/bash
#
# Example shell script to run DPClust on a multi-sample case
#BSUB -J DPClust_ICGC_PCA035
#BSUB -W 24:00
#BSUB -n 4
#BSUB -R "rusage[mem=32000]"
#BSUB -M 32000
#BSUB -o DPClust_%J.out
#BSUB -e DPClust_%J.err

module load R/4.6.1-mkl2025update2
export R_LIBS_USER=$HOME/R

mkdir -p output
R --vanilla --slave -q -f dpclust_pipeline.R --args -r 1 -d ../extdata/our_data/Data_shared/ -o output -i ../extdata/our_data/ourdata.txt --mut_assignment_type 2
