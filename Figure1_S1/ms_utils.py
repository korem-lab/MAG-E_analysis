import os
import pandas as pd
from scipy.stats import entropy
from scipy.spatial.distance import cdist
from subprocess import run

def read_motus(motus):
    """
    Parses the motus profile.
    """
    with open(motus) as f:
        records = [e.strip().split('\t') for e in f if not e.startswith('#')]
    motus = pd.DataFrame(records, columns=['taxa', 'abundance'])
    motus.abundance = motus.abundance.astype(float)
    return motus

def compute_MASH_paste(sketches, out_name,force=False):
    """
    Combines the mash sketches into a single multi-sketch file for distance analysis. 
    """
    if not force and os.path.exists(out_name):
        return out_name
    sktch_str = ' '.join(sketches)
    base=out_name.replace('.msh','')
    run(f'mash paste {base} {sktch_str}', shell=True)

def compute_MASH_distance(mash_list_a, mash_list_b, paste_pref_a, paste_pref_b, mash_dir, dist_matrix_name, force=False):

    # paste all the sketches from each
    paste_a_file = os.path.join(mash_dir, f'{paste_pref_a}_all.msh')
    paste_b_file = os.path.join(mash_dir, f'{paste_pref_b}_all.msh')
    compute_MASH_paste(mash_list_a, paste_a_file)
    compute_MASH_paste(mash_list_b, paste_b_file)

    dist_file = os.path.join(mash_dir, f'{dist_matrix_name}_mash_dist.tsv')
    if not force and os.path.exists(dist_file):
        df = pd.read_csv(dist_file, header=None, delimiter='\t')
        df.columns = [paste_pref_a, paste_pref_b, 'dist', 'pval', 'nkmers']
        return df
    run(f'mash dist {paste_a_file} {paste_b_file} > {dist_file}', shell=True)
    df = pd.read_csv(os.path.join(dist_file), header=None, delimiter='\t')
    df.columns = [paste_pref_a, paste_pref_b, 'dist', 'pval', 'nkmers']
    return df

def alpha_diversity_MOTUS(motuses):
    alpha_divs = list()
    for motus in motuses:
        sample = os.path.basename(motus).replace('.mts', '')
        motus_df = read_motus(motus)
        ent = entropy(motus_df.abundance)
        alpha_divs.append([sample, ent])
    alpha_divs = pd.DataFrame(alpha_divs, columns=['sample', 'ent'])
    alpha_divs['tool'] = alpha_divs['sample'].apply(lambda x: x.split('_')[0])
    return alpha_divs

def bray_curtis_dist_MOTUS(motuses_a, motuses_b, force=False):
    # read in motus
    mts_a = [read_motus(e) for e in motuses_a]
    mts_b = [read_motus(e) for e in motuses_b]
    M_a = pd.concat([e.abundance for e in mts_a],axis=1).T # S x F
    M_b = pd.concat([e.abundance for e in mts_b],axis=1).T # S x F
    D = cdist(M_a,M_b,'braycurtis')
    idx = [os.path.basename(e).replace('.mts', '') for e in motuses_a]
    col = [os.path.basename(e).replace('.mts', '') for e in motuses_b]
    D = pd.DataFrame(D, index=idx, columns=col)
    return D

