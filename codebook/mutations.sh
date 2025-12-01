#!/bin/bash

## Call mutations within this cohort. $1 is the base directory of the cohort $2 is the number of jobs to pass to mutato

bd=$1
j=$2
sample_sheet=$3

if [ ! -e $bd/mutations ];
then
        mkdir $bd/mutations
fi

cd $bd
python "$(realpath $bd/codebook/python/create_sample_sheet.py)" $bd 1


## Mutato step
cd $bd/alignments
mutato analyze --alt-reads=8 \
               --min-mapq=10 \
               --min-end-dist=15 \
               --bg-ratio=20 \
               --germline-ratio=3 \
               --hotspots="/home/annalam/homo_sapiens/mutation_hotspots.tsv" \
               --threads=$j \
               --output-dir="$bd/mutations" \
               /home/annalam/homo_sapiens/hg38.fa \
               $bd/sample_sheet.tsv


## Run variant calling on this cohort
cd $bd/mutations
mutato_test_bladder annotate $bd/annotations/cosmic_77_hg38.jls
mutato_test_bladder annotate $bd/annotations/clinvar-2023-11-12_hg38.jls
mutato_test_bladder somatic --bl-path="/home/amurtha/datasets/bladder/somatic_mutations.blacklist" --protein_altering=true --min-germline-reads=20 > ../somatic_mutations_raw.tsv
python "$(realpath $bd/codebook/python/remove_chip.py)" $bd

