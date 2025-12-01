#!/bin/bash

bd=[PROJECT_DIRECTORY]
j=10        #Number of parallel jobs
num_reads=4 #Minimum number of reads to call a rearrangement

cd $bd/codebook
## Perform sequencing statistics ##

## Perform mutation calling

echo "Perform mutation calling" 

cd $bd/codebook
bash mutations.sh $bd $j $bd/sample_sheet.tsv

## Perform CNA calling 

cd $bd/codebook
bash cna.sh $bd $j 

## Perform rearrangement calling 

cd $bd/codebook
bash rearrangements.sh $bd $j $num_reads
