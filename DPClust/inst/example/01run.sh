#!/bin/bash
#
# Example shell script to run DPClust on a single sample
#
mkdir -p output
R --vanilla --slave -q -f dpclust_pipeline.R --args -r 1 -d ../extdata/our_data/Data/ -o output -i ../extdata/our_data/ourdata.txt
