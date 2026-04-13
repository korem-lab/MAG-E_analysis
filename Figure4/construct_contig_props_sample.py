import sys
import pandas as pd
import numpy as np
import os
import gzip
from subprocess import run
from scipy.spatial.distance import cosine

def get_contig_name(hdr):
    """get contig name from fasta header."""
    c = hdr.strip().split()[0]
    if c.startswith('>'):
        c = c[1:]
    return c

class Fasta:
    def __init__(self, hdr, seq, fold=80):
        self.hdr = hdr
        self.seq = seq
        self.fold = fold

    def write(self, fs):
        fs.write(
            f'>{self.hdr}\n' +
            '\n'.join([self.seq[i:i+self.fold] for i in range(0, len(self.seq), self.fold)]) +
            '\n'
        )

    def __repr__(self):
        return f'Fasta(hdr={self.hdr}, seq={self.seq[:10]})'

    def __len__(self):
        return len(self.seq)

def parse(fs, fa_cls, *args, **kwargs):
    '''Input: list of contig fasta file names.'''
    line = next(fs)
    while line[0] == '>':
        # strip header, get rid of '>', and split by ':'
        hdr = line.strip()[1:]
        line = next(fs)  # move to seq
        seq = list()
        while line[0] != '<':
            seq.append(line.strip())
            line = next(fs, False)
            if not line:
                break
        # reached header for next elem
        yield fa_cls(hdr, ''.join(seq), *args, **kwargs)
        if not line:
            break

def initialize_contig_properties_df(sample, contigs):
    records = list()
    with open(contigs) as f:
        cntgs = [e for e in parse(f, Fasta)]
        records += [(sample,get_contig_name(e.hdr)) for e in cntgs]
    df = pd.DataFrame(records, columns=['sample', 'contig'], index=[f'{s}-{c}' for s,c in records])
    return df

def attach_sequences(cp_df, sample, contigs):
    cntgs = list()
    with open(contigs) as f:
        cntgs += [(f'{sample}-{get_contig_name(e.hdr)}', e.seq) for e in parse(f,Fasta)]
    cntgs = pd.Series([seq for _,seq in cntgs], index=[key for key,_ in cntgs])
    cp_df['seq'] = cntgs
    return cp_df


### --- TNF calculation aux code ---
# Base encoding
_BASE2INT = np.zeros(256, dtype=np.uint8)
_BASE2INT[ord('A')] = 0
_BASE2INT[ord('C')] = 1
_BASE2INT[ord('G')] = 2
_BASE2INT[ord('T')] = 3
# Reverse complement for 4-mers (8-bit integers)
_RC = np.zeros(256, dtype=np.uint8)
for k in range(256):
    x = k
    rc = 0
    for _ in range(4):
        rc = (rc << 2) | (3 - (x & 3))
        x >>= 2
    _RC[k] = rc
# Canonical index: map each 4-mer to 0..135
_CANONICAL_INDEX = np.full(256, -1, dtype=np.int16)
canonical_kmers = []
for k in range(256):
    rc = _RC[k]
    canon = min(k, rc)
    if canon not in canonical_kmers:
        canonical_kmers.append(canon)
canonical_kmers.sort()
for i, k in enumerate(canonical_kmers):
    _CANONICAL_INDEX[k] = i
    _CANONICAL_INDEX[_RC[k]] = i

def tnf_136(seq, raw=False):
    counts = np.zeros(136, dtype=np.uint32)
    s = seq.encode("ascii")
    kmer = 0
    valid = 0

    for c in s:
        b = _BASE2INT[c]
        if b == 0 and c != ord('A'):
            # non-ACGT char (e.g. N) → reset
            kmer = 0
            valid = 0
            continue

        kmer = ((kmer << 2) | b) & 0xFF
        valid += 1
        if valid >= 4:
            idx = _CANONICAL_INDEX[kmer]
            counts[idx] += 1
    if raw:
        return counts
    return counts / counts.sum()

def genome_tnf_dist(fl):
    with gzip.open(fl, 'rt') as f:
        frag_tnfs = [tnf_136(e.seq, raw=True) for e in parse(f, Fasta)]
        counts = np.vstack(frag_tnfs).sum(0)
        return counts/counts.sum()

def add_genome_properties(straindb, sample):
    files = pd.Series(straindb.FileLocation.unique(), index=straindb.FileLocation.unique())
    straindb['genome_tnf_dist'] = straindb.FileLocation.map(files.progress_apply(genome_tnf_dist))
    straindb['genome_tnf_dist'] = straindb.genome_tnf_dist.apply(lambda x: np.array2string(x, separator=' '))
    return straindb

def compute_tnf_properties(cp_df):
    assert 'seq' in cp_df.columns
    cp_df['tnf_dist_raw'] = cp_df.seq.progress_apply(tnf_136)
    cp_df['tnf_dist_genome_delta_raw'] = cp_df.groupby(level=0).apply(
        lambda x: np.nan if (isinstance(x.genome_tnf_dist.iloc[0],float)) else cosine(x.tnf_dist_raw.iloc[0],x.genome_tnf_dist.iloc[0])
    )

def compute_shared(cp_df):
    cp_df['n_shared']  = cp_df.key.map(cp_df.key.value_counts())
    return cp_df

def read_jgi_cov_mat(filename):
    mat = pd.read_csv(filename, sep='\t', index_col=0)
    mat = mat[[e for e in mat.columns if (e.endswith('bam') or e.endswith('bam-var'))]]
    mat.columns = [
        f'cov_{e.split("_")[1].replace(".bam","")}' if e.endswith('bam') else f'var_{e.split("_")[1].replace(".bam-var", "")}'
        for e in mat.columns
    ]
    return mat[[e for e in mat.columns if e.startswith('cov')]], mat[[e for e in mat.columns if e.startswith('var')]]

def jgi_summarize(bams, filename):
    log = os.path.splitext(filename)[0] + '.log'
    if os.path.exists(filename):
        return
    run(f'jgi_summarize_bam_contig_depths --outputDepth {filename} {bams} 2> {log}',shell=True)

def coverage_dist_across_samples(x, coverage):
    coverage_genome = coverage.loc[x.contig,:]
    mean_cov = coverage_genome.mean(axis=0)
    dist = np.sqrt((coverage_genome - mean_cov)**2).sum(axis=1)
    return dist

def compute_mapping_properties(ts, bam_dir, gt, dataset):
    # filter to relevant (target) sample
    gt = gt.loc[gt['sample' ]== ts]
    # compute the count matrix
    bams_str = ' '.join([os.path.join(bam_dir, f'{ts}_{ms}.bam') for ms in dataset])
    cov_mat = os.path.join(bam_dir, f'{ts}_count_mat.tsv')
    jgi_summarize(bams_str, cov_mat)
    cov_mat, var_mat = read_jgi_cov_mat(cov_mat)
    records = list()
    records.append(
        (
            'cov_mean_cntg_dist_all_raw', 
            gt.groupby('genome').apply(lambda x: coverage_dist_across_samples(x, cov_mat))
        )
    )
    mp = pd.DataFrame({k:v for k,v in records}).reset_index(level=0)
    return mp

def overlapping(cstart, cend, astart, aend, min_percent_overlap=.20):
    # switch rc coords
    cstart, cend = (cstart, cend) if cstart < cend else (cend, cstart)
    # contig constained in anno
    if astart <= cstart <= cend <= aend:
        return True
    if cstart <= astart <= aend <= cend:
        return True
    if (cstart <= astart <= cend) and ((cend-astart) / (aend-astart) > min_percent_overlap):
        return True
    if (cstart <= aend <= cend) and ((aend-cstart) / (aend-astart) > min_percent_overlap):
        return True
    return False

def compute_annotation_properties(cp_df, gt, anno_df):
    anno_df = pd.read_csv(anno_df)
    gt_anno = pd.merge(gt, anno_df, on='ref')
    cp_df['is_prophage'] = cp_df.contig.isin(
        gt_anno[gt_anno.type == 'Provirus'][
            gt_anno[gt_anno.type=='Provirus'].apply(
                lambda x: overlapping(x.ref_start, x.ref_end, x.start, x.end), axis=1
            )
        ].contig
    )
    return cp_df

if __name__ == '__main__':
    sample = sys.argv[1] # sample name
    assembler = sys.argv[2] # assembler name
    contigs = sys.argv[2] # sample's contigs
    gt_table = sys.argv[3] # sample's ground truth table
    all_datasets = sys.argv[4] # binning mode all_datasets.csv
    bam_dir = sys.argv[5] # directory containing all bam files for all reads mapped against all contigs

    cp_table = initialize_contig_properties_df(sample, contigs)
    cp_table = attach_sequences(cp_table, sample, contigs)
    gt_withprops = pd.read_csv(gt_table)
    gt_withprops = add_genome_properties(gt_withprops, sample)
    cp_table = pd.merge(cp_table, gt_withprops.drop(['sample','contig'],axis=1).set_index('key'), left_index=True, right_index=True, how='left')
    cp_table = cp_table.reset_index().rename({'index':'key'},axis=1)
    # drop all auxiliary info related to each unique alignment
    cp_table = cp_table.drop(
        ['ref','ref_start','ref_end','ref_length','pident','nident','aln_length']
    ,axis=1).drop_duplicates()
    cp_table['genome_tnf_dist'] = cp_table.genome_tnf_dist.apply(
        lambda x: np.nan if isinstance(x,float) else np.fromstring(x.strip('[]'),sep=' ')
    )

    dataset_all = pd.read_csv(all_datasets)
    dataset_all = dataset_all[dataset_all.target_sample == sample]

    cp_table = cp_table.pipe(
        compute_tnf_properties
    ).pipe(
        compute_shared
    )

    mapping_properties = compute_mapping_properties(
        sample, bam_dir, gt_withprops, dataset_all.dataset, 
    )
    mapping_properties['key'] = mapping_properties.contig.apply(lambda x: f'{sample}-{x}')
    cp_table.drop('seq',axis=1,inplace=True)
    cp_table['assembler'] = assembler
    assert cp_table.shape[0] == mapping_properties.shape[0]
    cp_table = pd.merge(cp_table, mapping_properties, on=['key', 'genome'])
    cp_table.rename({'contig_x':'contig'},axis=1,inplace=True)
    cp_table.drop(
        ['contig_y', 'genome_coverage_y'],
    axis=1,inplace=True)

    cp_table = compute_annotation_properties(cp_table, gt_withprops, 'genomad_annotations.csv')
    cp_table.to_csv(f'{sample}_{assembler}_contig_properties.csv')
