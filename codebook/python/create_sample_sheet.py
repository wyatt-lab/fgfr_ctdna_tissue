import sys
import pandas as pd
import os

## import alt ids

bd = sys.argv[1]


### Import all alignment files

alignments = os.listdir('%s/alignments' % bd)
alignments = [a.split('.bam')[0] for a in alignments if not a.endswith('.bai')]

df = pd.DataFrame({'SAMPLE':alignments})

df['TYPE'] = 'Cancer'
df.loc[df['SAMPLE'].str.contains('WBC'), 'TYPE'] = 'WBC+background'

df['PATIENT'] = df['SAMPLE'].str.split('_').str[0]
df['ALT_FRAC'] = 0.01

df = df[['SAMPLE','PATIENT','TYPE','ALT_FRAC']]

df = df.sort_values('PATIENT')

df.to_csv("%s/sample_sheet.tsv" % bd, sep = '\t', index = None)

