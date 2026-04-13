import os
import sys
import pandas as pd
import numpy as np
import glob

def parse_genome_measurement_files(score_files, min_cov, metric=None, isolate_only=True):
    score  = list()
    for sf in score_files:
        scr = pd.read_parquet(sf)
        if metric:
            scr = scr[scr.metric == metric] 
        score.append(scr)
    score = pd.concat(score)
    # filter for genomes above min coverage
    score['genome_coverage'] = (score['genome_n_reads'] * 250) / score.genome_length
    score = score[score.genome_coverage >= min_cov]
    if isolate_only:
        score = score[score.is_isolate]
    score = score.reset_index(drop=True)
    return score

def recoverable_genome_set(score_files, mode, min_cov, min_rc, min_pr):
    scores = parse_genome_measurement_files(score_files, min_cov=min_cov)
    if mode == 'qf_recovered':
        scores_rec = scores[scores.checkM2_isHQ & scores.GUNC_isPass]
    else: #mode == 'gt_recovered':
        scores_rec = scores.groupby(['binning_mode', 'binner', 'assembler', 'sample', 'genome']).filter(
            lambda x: (x[x.metric == 'cov_rc'].value.iloc[0] >= min_rc) and (x[x.metric == 'cov_pr'].value.iloc[0] >= min_pr)
        )
    recovered_genomes = scores_rec[['sample', 'genome']].drop_duplicates()
    scores = scores.groupby(['binning_mode', 'binner', 'assembler'],group_keys=False).apply(
        lambda x: pd.merge(recovered_genomes, x, how='left', on=['sample', 'genome'])
    ).reset_index(drop=True)
    scores = scores[scores.metric.notna()]
    return scores, recovered_genomes

def to_percentiles(data):
    name = data.columns[0]
    if name == 'clen_raw':
        name = 'contig_len_raw'
        data.columns = [name, 'clen_raw']
    data = data.dropna()
    data.sort_values(by=name, inplace=True)
    data['clen_csum'] = data.clen_raw.cumsum()
    percentiles = (np.arange(start=1, stop=101) * data.clen_raw.sum()/100).astype(int)
    data[f'{name}_pctl'] = data.clen_csum.apply(lambda x: np.searchsorted(percentiles, x)).astype(int)

    # downgrade the percentile if the majority (> 50% length) of a contig is present
    # in the lower percentile
    data[f'{name}_pctl'] = data.progress_apply(
        lambda x: x[f'{name}_pctl']
        if x[f'{name}_pctl'] == 0 else x[f'{name}_pctl'] - 1
        if ((x.clen_csum - percentiles[int(x[f'{name}_pctl'])-1]) < x.clen_raw/2.0)
        else x[f'{name}_pctl'], axis=1
    ).astype(int)

    # compute the last element of each percentile .
    # -1 because we want the last element of each percentile, not the first of each
    invpctl = data.iloc[
        np.searchsorted(data[f'{name}_pctl'].values, np.arange(100),side='right')-1
    ][name].reset_index(drop=True)
    # map each percentile (0-99) to its inverse 
    data[f'{name}_invpctl'] = data[f'{name}_pctl'].map(invpctl)
    return data[[f'{name}_pctl', f'{name}_invpctl']]

if __name__ == '__main__':
    cp_dir = sys.argv[1]
    all_props = glob.glob(os.path.join(cp_dir, 'E*contig_properties.csv')) # per-sample contig properties produces by construct_contig_props_sample.py
    all_props = pd.concat([pd.read_csv(e, index_col=0) for e in all_props])
    all_props.reset_index(drop=True,inplace=True)
    all_props.rename({
        'tnf_dist_from_mean_of_cntgs':'tnf_dist_from_mean_of_cntgs_raw', 
    },inplace=True, axis=1)

    # filter to the recoverable genomes
    scores, rcvgnms = recoverable_genome_set(
        glob.glob(os.path.join('../MAG-E_output/*genome_metrics.parquet')), min_cov=2.5, min_rc=.7, min_pr=.9
    )
    scores = scores[scores.metric == 'cov_fs']
    all_props = pd.merge(all_props, rcvgnms, on=['sample', 'genome'])

    for prop in [e for e in all_props.columns if '_raw' in e]:
        print('computing', prop, flush=True)
        all_props = pd.merge(
            all_props, to_percentiles(all_props[[prop,'clen_raw']]), 
            left_index=True, right_index=True, how='left'
        )
        if prop != 'clen_raw':
            all_props.drop(prop, axis=1, inplace=True)
    all_props.to_parquet(os.path.join(cp_dir, 'rcvgnm_contig_properties.parquet'))