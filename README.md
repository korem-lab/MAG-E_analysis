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

For each of the 100 target samples, we binned them in the context of 49 other randomly selected samples from the 575 total when in multi-sample binning mode. For single-sample binning mode only the sample itself was used. The corresponding samples for these binning modes are found in `MAGGenerationTasks/all_datasets.csv` and `MAGGenerationTasks/single_datasets.csv` respectively. For the partial multi-sample mode, we used the file `maggie_vs_maggie_mash_dist.csv` in `./FigureS1` and selected for each target selected the 20 closest with `MAGGenerationTasks/build_mash20.py`

## Figure 1 and Figure S1

### Figure 1b
We converted the `genome_metrics.parquet` files of MAG-E to csv to produce
`IsolatevMAG_per_genome_fscore.csv`. (WHICH WE DO WITH CODE xxx)
Running:
```
Rscript Figure1/LMM_isolatevmag.R
```
Runs the statistical test in Figure 1b. 
We construct the Figure 1b plot using the functions in the Figure 1b section of `manuscript_plots.ipynb`.

## Figure 2
MAG-E produces various report files of per-genome and contig-level metrics, which it uses as input to linear-mixed models implemented in R. Some analyses here are not directly supported in MAG-E, but form part of the manuscript. 


The file `Figure2/per_genome_metrics.csv` is produced by MAG-E upon running all 3600 MAG-generation tasks specified in the manuscript. We then script:
```
Rscript Figure2/LMM_optimal_mag_pipeline.R Figure2 true
```
Which writes the estimated marginal means from the model to files:
- all_pipelines_fscore.csv 
- all_pipelines_recall.csv 
- all_pipelines_precision.csv 

and prints the output of the various statistical analyses used in Figure 2. 

We then plot these outputs to get the panels of Figure 2 using the functions in the Figure 2 section of the `manuscript_plots.ipynb` notebook.

## Figure 3

Figure 3 uses `Figure2/per_genome_metrics.csv`. We run 
```
Rscript Figure2/LMM_optimal_mag_pipeline.R Figure2 false
```
giving the same output, other than including now the DAS configurations
and running the statistical comparisons with DAS configurations included, some of which are used in Figure 3. 
We then plot these outputs to get the panels of figure three using the functions
in Figure 3 section of `manuscript_plot.ipynb` notebook.

INCLUDE THOSE FILES HERE
## Figure 4

## Figure 5

