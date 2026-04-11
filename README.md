# MAG-E_analysis
Code and analysis guide for manuscript, End-to-end evaluation of pipelines for metagenome-assembled genomes reveals hidden performance gaps. 

## Building the MAG-E DB for the manuscript

All manuscript pipeline evaluations by MAG-E and additional analyses are based on simulated metagenomic datasets. These are build (using MAG-E) from a MAG-E database (which is a collection of hierarchically clustered genomes plus metadata) and real metagenomic samples. In the manuscript, we
build the MAG-E database from the Unified Human Gastrointestinal Genome collection, UHGG v2.0.2.

We first downloaded the UHGG v2.0.2 metadata file, `genomes-all-metadata.tsv` from https://ftp.ebi.ac.uk/pub/databases/metagenomics/mgnify_genomes/human-gut/v2.0.2/. Each row of the metadata contains an ftp link to one genome gff in the collection. Each gff contains annotations, and all fasta elements for each genome. We extracted the fasta elements from each genome gff, and wrote them to a compressed fasta file by running `DatabaseConstruction/extract_fasta.py` on each gff. 

With all genomes in fasta.gz format, and using the information in `genomes-all-metadata.tsv`, we ran MAG-E to construct the database. 


## Simulating real datasets
We used datasets from gut metagenomic samples from an Israeli cohort publicly available from ENA, PRJEB11532. We used all 676 samples sequenced on a Illumina HiSeq 2500 platform. We processed the reads with script `./SimulatingDatasets/process_raw_reads.sh`, where PhiX is XXX, Chm13_PLUSY is XXX, and ghc19 is XXX. 

We counted the number of read pairs after filtering, column `PostHGFRC54` in `SimulatingDatasets/read_metadata.csv`, and included samples with >= 5 million read pairs, a total of 575 samples were included. 

While all 575 samples were used to benchmark simulators, 100 were selected at random (selection in supplementary tables) for MAG pipeline evaluation. 

## Running MAG-generation tasks with MAG-E 
We followed the steps described in the MAG-E repo README in order to run MAG-generation tasks over the various tested pipelines using the MAG-E API (https://github.com/korem-lab/MAG-E).

For each of the 100 target samples, we binned them in the context of 49 other randomly selected samples from the 575 total when in multi-sample binning mode. For single-sample binning mode only the sample itself was used. The corresponding samples for these binning modes are found in `MAGGenerationTasks/all_datasets.csv` and `MAGGenerationTasks/single_datasets.csv` respectively. For the partial multi-sample mode, we used the file `maggie_vs_maggie_mash_dist.csv` in `./Figure1_S1` and selected for each target selected the 20 closest with `MAGGenerationTasks/build_mash20.py`

## Figure 1 and Figure S1

### Figure 1b
We converted the `genome_metrics.parquet` files output by MAG-E run on all 3600 MAG-generation tasks specified in the manuscript to csv to produce
`IsolatevMAG_per_genome_fscore.csv`. (WHICH WE DO WITH CODE xxx)
Running:
```
Rscript Figure1_S1/LMM_isolatevmag.R
```
Runs the statistical test in Figure 1b. 
We construct the Figure 1b plot using the functions in the Figure 1b section of `manuscript_plots.ipynb`.

### Figure 1def

For each simulated MAG-E and CAMISIM sample, we construct mOTUs profiles with default settings
```
motus profile -f <source>_<sample>_R1.fastq.gz -f <source>_<sample>_R2.fastq.gz -n <source>_<sample> -o <source>_<sample>.mts
```
where `<source>` would either be `maggie` `real` or `cami` for MAG-E, real, or CAMISIM derived reads respectively. We then ran the script `Figure1_S1/composition_analysis.py` to calculate alpha and beta diversity measure output tables. We construct the Figure 1def plots using the functions in the Figure 1def section of `manuscript_plots.ipynb`.

### Figure S1abc

Similarly, we constructed MASH sketches with:
```
zcat <source>_<sample>_R1.fastq.gz <source>_<sample>_R2.fastq.gz | mash sketch -r -s 50000 -m 1 -k 21 -I <source>_<sample> -o <source>_<sample>.msh -
```
and then ran script `Figure1_S1/mash_analysis.py` to calculate mash distance output tables, which we used to construct Figure S1abc using the functions in Figure S1abc section of `manuscript_plots.ipynb`.


## Figure 2 and Figure S2
MAG-E produces various report files of per-genome and contig-level metrics, which it uses as input to linear-mixed models implemented in R. Some analyses here are not directly supported in MAG-E, but form part of the manuscript. 


The file `Figure2_S2/per_genome_metrics.csv` is produced by MAG-E upon running all 3600 MAG-generation tasks specified in the manuscript. We then script:
```
Rscript Figure2_S2/LMM_optimal_mag_pipeline.R Figure2 true
```
Which writes the estimated marginal means from the model to files:
- all_pipelines_fscore.csv 
- all_pipelines_recall.csv 
- all_pipelines_precision.csv 

and prints the output of the various statistical analyses used in Figure 2. 

We then plot these outputs to get the panels of Figure 2 and S1 using the functions in the Figure 2 and S2 section of the `manuscript_plots.ipynb` notebook.

## Figure 3, S5, and S6

Figure 3 uses `Figure2_S2/per_genome_metrics.csv`. We run 
```
Rscript Figure2_S2/LMM_optimal_mag_pipeline.R Figure 2 false
```
giving the same output, other than including now the DAS configurations
and running the statistical comparisons with DAS configurations included, some of which are used in Figure 3. We then plot these outputs to get the panels of Figure 3, S5, S5 using the functions in Figure 3, S5, and S6 section of `manuscript_plots.ipynb` notebook.

INCLUDE THOSE FILES HERE

## Figure 4ab
The contig-level evaluations of MAG-E outputs `contig-level_metrics.parquet` files from which `Figure4ab/contig_property_matrics.csv` is constructed. We plot the curves in Figures 4ab from this data, using the functions in Figure 4ab section of `manuscript_plots.ipynb`.

## Figure 4cdef

The files:
- `mobileome_metrics_binner.csv`
- `mobileome_metrics_COMEbin_binning_mode.csv`
- `mobileome_metrics_METABAT2_binning_mode.csv`
- `mobileome_metrics_SemiBin2_binning_mode.csv`
are produced by MAG-E upon running all 3600 MAG-generation tasks specified in the manuscript. 
We then ran script: 
```
Rscript Figure4/LMM_mobileome_analysis.R
```
Which performs the statistical comparisons for figures 4bcde and writes them to 
- `mobileome_recall_pairs_by_binner.csv`: for the tests in Figure 4c
- `mobileome_recall_pairs_METABAT2.csv`:  for the tests in Figure 4d
- `mobileome_recall_pairs_SemiBin2.csv`:  for the tests in Figure 4e
- `mobileome_recall_pairs_COMEBin.csv`:  for the tests in Figure 4f.

We when plot the recall distributions in the `mobileome_metrics` csvs to get the panels of Figure 4cdef using the functions in Figure 4cdef section of `manuscript_plots.ipynb` notebook.

## Figure 5abef
We converted the `genome_metrics.parquet` from 3000 MAG-generation tasks (MaxBin2 was dropped due to lack of bins classified into HQ by CheckM2 measures) into the csv file `Figure5/MIMAG_metrics.csv`. We used this file to calculate estimated marginal means for each of the 30 MAG-pipelines over the quality control categories analyzed in Figure 5abef, and statistically compare their performance. We ran the script
```
Rscript Figure5abef/LMM_MIMAG_category_analysis.R
```
to calculate estimated marginal means and run the statistical comparison. This script outputs the files
- `MIMAG_precision_all_emmeans.csv`
- `MIMAG_recall_all_emmeans.csv`
which we we plot as the panels Figure5abef using the functions in Figure5abef section of `manuscript_plots.ipynb`.

## Figure 5cdgh, and S7-12
We took the `genome_metrics.parquet` output from MAG-E, and combined them into a csv `all_genome_metrics.csv`, and selected genomes with coverage >= 2.5x. We used this data to construct the scatter plots in panels Figure5cdef and S7-12 using the functions in Figure5cdgh section of `manuscript_plots.ipynb`.
We ran 
```
Rscript Figure5cdgh_S7_S12/LMM_CheckM_vs_MAG-E.R
```
to calculate marginal R2 values. 
