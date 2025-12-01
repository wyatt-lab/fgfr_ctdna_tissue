# -*- coding: utf-8 -*-
"""
Created on Mon Dec  2 11:36:08 2024

@author: amurtha
"""
# -*- coding: utf-8 -*-
"""
Created on Tue Jul  9 14:42:56 2024

@author: amurtha
"""

import pandas as pd
import numpy as np
import os
import subprocess
import sys

bd = sys.argv[1]

def get_label_annotation(x):
    if 'deletion' in x.lower(): 
        return 'Deletion'
    elif 'tandem duplication' in x.lower():
        return 'Tan_dup'
    elif 'interchromosomal translocation' in x.lower():
        return 'Inter_trans'
    elif 'intrachromosomal translocation' in x.lower():
        return 'Intra_trans'
    elif 'inversion' in x.lower():
        return 'Inversion'
    else:
        return ''

# =============================================================================
# 
# =============================================================================

re = pd.read_csv('%s/rearrangements/rearrangements_raw.tsv' % bd, sep = '\t')

re = re[~re['SAMPLE'].str.contains('WBC')]

re['Annotation_id'] = re['ANNOTATION'].apply(lambda x: get_label_annotation(x))

re['SV_id'] = re['CHROM.1']+'_'+re['STRAND.1'].map({'+':'plus','-':'minus'})+'_'+re['POSITION.1'].astype(str)+'_'+ \
    re['CHROM.2']+'_'+re['STRAND.2'].map({'+':'plus','-':'minus'})+'_'+re['POSITION.2'].astype(str)+'_'+ \
        re['Annotation_id']
        
  
# =============================================================================
# 
# =============================================================================

bed = re.copy()

b1 = bed[['CHROM.1','POSITION.1']]
b2 = bed[['CHROM.2','POSITION.2']]

b1.columns = ['Chrom','Start']
b2.columns = ['Chrom','Start']

bed = pd.concat([b1,b2], ignore_index = True).drop_duplicates()

bed['End'] = bed['Start'] + 1

bed.to_csv('%s/rearrangements/rearrangement_positions.bed' % bd, sep = '\t', index = None, header = None)

bf1 = '%s/rearrangements/rearrangement_positions.bed' % bd
bf2 = '%s/all_target_probes.bed' % bd
output_file = '%s/rearrangements/on_target_re.bed' % bd

command = ['bedtools', 'intersect', '-a', bf1, '-b', bf2, '-wa']

# Run the command and capture the output
with open(output_file, 'w') as out_fh:
    result = subprocess.run(command, stdout=out_fh, stderr=subprocess.PIPE)

# =============================================================================
#     
# =============================================================================

bed = pd.read_csv('%s/rearrangements/on_target_re.bed' % bd, sep = '\t', header = None, names = ['Chrom','Start','End'])

re = re[(re['POSITION.1'].isin(bed['Start'].tolist()))|(re['POSITION.2'].isin(bed['Start'].tolist()))]

# =============================================================================
# 
# =============================================================================

samples = pd.read_csv('%s/sample_sheet.tsv' % bd, sep = '\t')
samples['PATIENT'] = samples['PATIENT'].str.split('+').str[0]

re['PATIENT'] = re['SAMPLE'].map(dict(zip(samples['SAMPLE'],samples['PATIENT'])))

# =============================================================================
# 
# =============================================================================

curated = pd.read_csv('%s/rearrangements/rearrangements.tsv' % bd, sep = '\t')

if 'GENE_EFFECT' not in curated.columns.tolist():
    curated['GENE_EFFECT'] = np.nan
    curated['Note_gene_effect'] = np.nan

# =============================================================================
# 
# =============================================================================

curated = curated[curated['GENE_EFFECT'].notna()]
re = re.merge(curated[['SV_id', 'GENE_EFFECT', 'Note_gene_effect']].drop_duplicates(['SV_id', 'GENE_EFFECT']), on = 'SV_id', how = 'left')

re['Num_reads'] = re['SUPPORTING READS'].str.count(';') + 1

re = re[['PATIENT','SAMPLE','ANNOTATION','GENE_EFFECT',
          'Note_gene_effect', 'CHROM.1', 'POSITION.1', 'STRAND.1',
          'NEARBY FEATURES.1', 'CHROM.2', 'POSITION.2', 'STRAND.2',
          'NEARBY FEATURES.2', 'REPRESENTATIVE READ','Num_reads', 'SUPPORTING READS',
          'SIGNATURE', 'Annotation_id', 'SV_id']]

re.to_csv('%s/rearrangements/rearrangements.tsv' % bd, sep = '\t', index = None)
