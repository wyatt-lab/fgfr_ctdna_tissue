#!/bin/bash

## Call structural variant calling  within this cohort. $1 is the base directory of the cohort, $2 is the number of CPUs to use.

bd=$1
j=$2
min_reads=$3
reference=$4


if [ ! -e $bd/rearrangements/original ]
then 
    mkdir -p $bd/rearrangements/original
fi

if [ ! -e $bd/rearrangements/annotated ]
then 
    mkdir -p $bd/rearrangements/annotated
fi

cd $bd/alignments
    
echo *.bam | parallel -n$j '[ ! -e ../rearrangements/original/${x/.bam/.sv} ] && breakfast detect --max-frag-len=1000 --anchor-len=30 $x $4 > ../rearrangements/original/${x/.bam/.sv}'

cd $bd/rearrangements/original
breakfast filter --min-reads=$min_reads --output-dir=../annotated $bd/sample_sheet.tsv

cd $bd/rearrangements/annotated
echo *.sv | parallel -n$j 'breakfast annotate $x ~/homo_sapiens/ensembl_84/genes.bed > ${x/.sv/.new} && mv ${x/.sv/.new} $x'

cd $bd/rearrangements/
julia "$(realpath $bd/codebook/julia/annotate_rearrangements.jl)"
python "$(realpath $bd/codebook/python/filter_rearrangements.py)" $bd