import os
import sys
import pandas as pd
TOP=20
if __name__ == '__main__':

    # load datasets    
    bngds = pd.read_csv('all_datasets.csv')
    # load mash dists
    mashd = pd.read_csv(os.path.join('../FigureS1', 'maggie_vs_maggie_mash_dist.tsv'), sep='\t', header=None)
    mashd.columns = ['a','b','dist','pval','kmers']
    mashd.a = mashd.a.apply(lambda x: x.replace('maggie_',''))
    mashd.b = mashd.b.apply(lambda x: x.replace('maggie_',''))
    mashd = mashd[mashd.a.isin(bngds.target_sample.unique())] # filter to the targets
    # select closest 20
    mashd = mashd.groupby('a').apply(lambda x: x[x.b.isin(bngds[bngds.target_sample == x.a.iloc[0]].dataset)].sort_values('dist').iloc[:TOP]).reset_index(drop=True)
    mashd.drop(['pval', 'kmers'],axis=1,inplace=True)
    mashd.columns = ['target_sample', 'dataset', 'mash_dist']
    mashd.to_csv('mash20_datasets.csv')
