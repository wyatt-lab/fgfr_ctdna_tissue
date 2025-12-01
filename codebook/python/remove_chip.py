import pandas as pd
import numpy as np
import os
import subprocess
import sys

#Get base directory
bd = sys.argv[1]

# Import mutations and chiplist
muts = pd.read_csv(os.path.join(bd, "somatic_mutations_raw.tsv"), sep = '\t')
ch = pd.read_csv(os.path.join(bd, 'somatic_mutations.chip'), sep = '\t', header = None, names = ['Chrom','Position','Ref allele','Mut allele', 'Patient'])
sample_sheet = pd.read_csv(os.path.join(bd, 'sample_sheet.tsv'), sep = '\t')
sample_sheet.columns = ['Sample','Patient','Type','alt_frac']

sample_sheet['Patient'] = sample_sheet['Patient'].str.split('+').str[0]

if not 'Patient' in muts.columns.tolist():
	muts = muts.merge(sample_sheet[['Sample','Patient']], on = 'Sample', how = 'left')

# Merge patient ID onto muts

if muts['Patient'].isna().any():
	print('At least 1 sample missing from sample sheet')
	print(muts[muts['Patient'].isna()])

# Remove chip from muts
ch['mut_id'] = ch['Chrom']+'.'+ch['Position'].astype(str)+'.'+ch['Ref allele']+'.'+ch['Mut allele']+'.'+ch['Patient']
muts['mut_id_pt'] = muts['Chrom']+'.'+muts['Position'].astype(str)+'.'+muts['Ref allele']+'.'+muts['Mut allele']+'.'+muts['Patient']
muts = muts[~muts['mut_id_pt'].isin(ch['mut_id'].tolist())]

muts = muts.drop('mut_id_pt', axis = 1)

muts['Mutant reads'] = muts['Mutant allele%'].str.split('(').str[1].str.split(' / ').str[0].astype(int)
muts['Total reads'] = muts['Mutant allele%'].str.split(')').str[0].str.split(' / ').str[1].astype(int)

muts['WBC mutant reads'] = muts['WBC allele%'].str.split('(').str[1].str.split(' / ').str[0].astype(int)
muts['WBC total reads'] = muts['WBC allele%'].str.split(')').str[0].str.split(' / ').str[1].astype(int)

muts['Allele_frequency'] = muts['Mutant reads'] / muts['Total reads']

# =============================================================================
# 
# =============================================================================
bed = muts.copy()

bed['End'] = bed['Position'] + bed['Ref allele'].str.len()
bed = bed[['Chrom','Position','End','Ref allele','Mut allele']]

bed.columns = ['Chrom','Start','End','Ref alelle','Mut allele']
bed = bed.drop_duplicates()

bed.to_csv(os.path.join(bd, 'somatic_mutations.bed'), sep = '\t', index = None, header = None)

bf1 = os.path.join(bd, 'somatic_mutations.bed')
bf2 = os.path.join(bs, 'all_target_probes.bed')
output_file = os.path.join(bd, 'on_target.bed')

command = ['bedtools', 'intersect', '-a', bf1, '-b', bf2, '-wa']

# Run the command and capture the output
with open(output_file, 'w') as out_fh:
    result = subprocess.run(command, stdout=out_fh, stderr=subprocess.PIPE)
    
# =============================================================================
#     
# =============================================================================

on_target = pd.read_csv(os.path.join(bd, 'on_target.bed'), sep = '\t', header = None, names = ['Chrom','Position','Position.1','Ref allele','Mut allele'])
on_target = on_target.drop_duplicates()

muts['mut_id'] = muts['Chrom']+'.'+muts['Position'].astype(str)+'.'+muts['Ref allele']+'.'+muts['Mut allele']
on_target['mut_id'] = on_target['Chrom']+'.'+on_target['Position'].astype(str)+'.'+on_target['Ref allele']+'.'+on_target['Mut allele']

muts = muts[muts['mut_id'].isin(on_target['mut_id'].tolist())]
muts_off = muts[~muts['mut_id'].isin(on_target['mut_id'].tolist())]

# =============================================================================
# 
# =============================================================================

muts = muts[['Patient','Sample', 'Chrom', 'Position', 'Ref allele', 'Mut allele', 'Gene',
       'Effect', 'Mutant allele%', 'WBC allele%', 'BG allele%', 'GNOMAD','COSMIC','ClinVar',
       'Strand bias', 'IGV link', 'Mutant reads','Total reads','WBC mutant reads','WBC total reads','Allele_frequency']]

muts_off = muts_off[['Patient','Sample', 'Chrom', 'Position', 'Ref allele', 'Mut allele', 'Gene',
       'Effect', 'Mutant allele%', 'WBC allele%', 'BG allele%', 'GNOMAD','COSMIC','ClinVar',
       'Strand bias', 'IGV link', 'Mutant reads','Total reads','WBC mutant reads','WBC total reads','Allele_frequency']]


# =============================================================================
#
# =============================================================================

muts_off.to_csv(os.path.join(bd, "somatic_mutations_offtarget.tsv"), sep = '\t', index = None)
muts.to_csv(os.path.join(bd, "somatic_mutations.tsv"), sep = '\t', index = None)

