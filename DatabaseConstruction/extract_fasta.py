import os
import gzip
import sys
import glob
import tqdm
def split_gfffasta_into_separate_files(genomes):
    for fl in tqdm.tqdm(genomes):
        with gzip.open(fl.replace('.fasta.gz', '.gff.gz'), 'rb') as fin, gzip.open(fl, 'wb') as faout:
            dump = fin.read()
            fasta_pos = dump.find(b'##FASTA')
            _, fasta = dump[:fasta_pos], dump[fasta_pos+8:]
            faout.write(fasta)

if __name__ == '__main__':
    split_gfffasta_into_separate_files(sys.argv[1:])