import pandas as pd
import sys
from subprocess import run

if __name__ == '__main__':
    mpa_fl = sys.argv[1]
    with open(mpa_fl) as f:
        data = [e.strip().split('\t') for e in f if ('s__' in e and 't__' not in e)]
    df = pd.DataFrame(data, columns=['taxa', 'ncbi', 'abundance'])
    df['Genome'] = [f'Genome{i}' for i in range(1,len(df)+1)]
    df = df[['Genome', 'abundance', 'taxa']]
    df.columns=['#OTU ID', 'Sample1', 'taxonomy']
    df.taxonomy = df.taxonomy.apply(lambda x :x.replace('|', ';'))
    abund = mpa_fl.replace('.mpa', '.abund.tsv')
    biom = mpa_fl.replace('.mpa', '.biom')
    df.to_csv(abund, sep='\t', index=None)
    run(f'biom convert -i {abund} -o {biom} --to-json --table-type "OTU table"',shell=True)
