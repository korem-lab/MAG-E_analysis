# MAG-E_analysis
Code and analysis guide for manuscript, End-to-end evaluation of pipelines for metagenome-assembled genomes reveals hidden performance gaps. 

Note that all csv are compressed to save space, please cd into the repository and uncompress with 
```
find . -name *.csv | while read l; do echo $l;  gunzip $l; done
```
before running code. 

## Building the MAG-E DB from UHGG v2.0.2

To simulate metagenomes with MAG-E we constructed a MAG-E DB from the Unified Human Gastrointestinal Genome collection, UHGG v2.0.2. We first downloaded the UHGG v2.0.2 metadata file, `genomes-all-metadata.tsv` from https://ftp.ebi.ac.uk/pub/databases/metagenomics/mgnify_genomes/human-gut/v2.0.2/. Each row of the metadata contains an ftp link to one genome gff in the collection. Each gff contains annotations, and all fasta elements for each genome. We extracted the fasta elements from each genome gff, and wrote them to a compressed fasta file by running `DatabaseConstruction/extract_fasta.py` on each gff. 

With all genomes in fasta.gz format, and using the information in `genomes-all-metadata.tsv`, we ran MAG-E to construct the database using the MAG-E command. 
```
python -m maggie make-maggie-db
```


## Simulating real datasets
We used datasets from gut metagenomic samples from an Israeli cohort publicly available from ENA, PRJEB11532. We used all 676 samples sequenced on a Illumina HiSeq 2500 platform. We quality filtered the reads with trimmomatic and removed human and phix174 as described in manuscript. We counted the number of read pairs after filtering, column `PostHGFRC54` in `SimulatingDatasets/read_metadata.csv`, and included samples with >= 5 million read pairs, a total of 575 samples were included. 

We simulated these samples with MAG-E calling the commands:
```
python -m maggie make-mirrors
python -m maggie simulate-mgx
```

To simulate reads with CAMISIM we first constructed a MetaPhlAn4 taxonomic profile for sample using default settings and the default database `mpa_vJun23_CHOCOPhlAnSGB_202307`. We then converted each resulting .mpa file to a .biom file format with the script `Figure1_S1/convert_mpa_to_biom.py`. These .biom files we passed as input to CAMISIM to simulate samples. CAMISIM takes as input a config.ini file for each sample in order to simulate reads. These can be found in `Figure1_S1/camisim_configs`. The settings were kept as default other than the `size` parameter which specifies how many base pairs to sequence. To sequence a similar number of reads as present in each sample we set `size` to `n_pairs * 300 / 1_000_000_000` as stated in manuscript. We then simulate samples with in the profile mode with the command 
```
python metagenome_from_profile.py -p <sample>.biom -tmp ./<sample> -o cami_out/<sample> -c <sample>.ini
```
where `<sample>` is the name of the sample.

While all 575 samples were used to benchmark simulators, 100 were selected at random (selected samples listed in supplementary tables) for MAG pipeline evaluation. 

## Running MAG-generation tasks with MAG-E 
We followed the steps and commands described in the MAG-E repo README in order to run MAG-generation tasks over the various tested pipelines using the MAG-E API (https://github.com/korem-lab/MAG-E). The raw analysis output files which then used for the manuscript analyses are found in `MAG-E_output/`.

MAG-E explores binning modes which determines which samples are used to bin any target sample. For the single sample mode, only the target sample itself is used, and the corresponding binning mode file input into MAG-E is found in `MAGGenerationTasks/single_datasets.csv`. For multi-sample mode, each of the 100 target samples were binned in the context of 49 other randomly selected samples from the 575 total. The corresponding samples are found in `MAGGenerationTasks/all_datasets.csv` and `MAGGenerationTasks/single_datasets.csv` respectively. For the partial multi-sample mode, we used the file `maggie_vs_maggie_mash_dist.csv` in `./Figure1_S1` and selected for each target selected the 20 closest with `MAGGenerationTasks/build_mash20.py`

## Figure 1 and Figure S1

### Figure 1b
We ran
```
python -m maggie calc-per-genome-metrics
python -m maggie evaluate-pipelines
```

which compute per-genome metrics and writes them to `genome_metrics.parquet` files. We provide the files in `MAG-E_outputs` for allall 3600 MAG-generation tasks (plus the DAS Tool wrapper tasks) specified in the manuscript, and wrote the F-score metrics to a csv `Figure1_S1/IsolatevMAG_per_genome_fscore.csv` 
Running:
```
Rscript Figure1_S1/LMM_isolatevmag.R
```
Runs the statistical test in Figure 1b on this csv. We construct the Figure 1b plot using the functions in the Figure 1b section of `manuscript_plots.ipynb`.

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
Running
```
python -m maggie evaluate-pipelines
```
on the raw `genome_metrics.parquet` output files constructed by MAG-E (provided in `MAG-E_output`) runs the code for analysis Figure 2 and S2. Running this command calculates a consistent set of recoverable genomes and writes their associated per-genome metrics to csv (provided in `Figure2_S2/per_genome_metrics.csv`). MAG-E then uses this csv as input to a linear-mixed model which calculates estimated marginal means, and runs statistical comparisons. This model is provided here, and can be run on the csv with the command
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

Figure 3 uses also uses `Figure2_S2/per_genome_metrics.csv`. We run 
```
Rscript Figure2_S2/LMM_optimal_mag_pipeline.R Figure 2 false
```
giving the same output (included in the directory `Figure3_S5_S6`) including now the DAS configurations, and running the statistical comparisons with DAS configurations included, some of which are used in Figure 3. We then plot these outputs to get the panels of Figure 3, S5, S5 using the functions in Figure 3, S5, and S6 section of `manuscript_plots.ipynb` notebook.

# Figure 4
## Figure 4ab
MAG-E takes a contig-property table (a contig-by-property table) to analyze the performance on particular classes of contigs. 
We calculate contig properties explored in the manuscript (TNF dist, coverage dist, prophage, and shared elements) using `Figure4/construct_contig_props_sample.py`, which calculates the raw values for the TNF and coverage distance properties shown in 4ab and outputs a contig property table. The raw TNF and coverage distances are discretized and registered across the dataset globally in `Figure4/construct_contig_props_dataset.py` by computing the percentile for these distances for each contig across the entire dataset. The percentile distances for TNF and coverage are contig-level properties for which the recall is calculated using
```
python -m maggie calc-contig-level-metrics
```
The output recall values are saved in raw contig property metric files. The files for the manuscript analysis are provided (`MAG-E_output/*cp_metrics.parquet` files) and as a csv in `Figure4/contig_property_metrics.csv`. We plot the curves in Figures 4ab from this data, using the functions in Figure 4ab section of `manuscript_plots.ipynb`.

## Figure 4cdef
GeNomad in default settings was used to annotate prophage elements for the contig property table. We summarize the GeNomad output in table `Figure4/genomad_annotations.csv`, and using the ground truth table for each sample, calculate if a contig originates in more than one genome (shared contig). Theses properties are added to the table by `Figure4/construct_contig_props_sample.py`. Calling 
```
python -m maggie calc-contig-level-metrics
```
on the contig property table calculates the recall for each contig category (provided in the `MAG-E_output/*cp_metrics.parquet` files for the manuscript analysis). 
These outputs are converted into the csv files:
- `mobileome_metrics_binner.csv`
- `mobileome_metrics_COMEbin_binning_mode.csv`
- `mobileome_metrics_METABAT2_binning_mode.csv`
- `mobileome_metrics_SemiBin2_binning_mode.csv`
used for statistical comparisons between the classes of contig (all, shared, prophage). 
Running the script: 
```
Rscript Figure4/LMM_mobileome_analysis.R
```
Performs the statistical comparisons for figures 4bcde and writes them to 
- `mobileome_recall_pairs_by_binner.csv`: for the tests in Figure 4c
- `mobileome_recall_pairs_METABAT2.csv`:  for the tests in Figure 4d
- `mobileome_recall_pairs_SemiBin2.csv`:  for the tests in Figure 4e
- `mobileome_recall_pairs_COMEBin.csv`:  for the tests in Figure 4f.

We then plot the recall in the `mobileome_metrics` csvs to get the panels of Figure 4cdef using the functions in Figure 4cdef section of `manuscript_plots.ipynb` notebook.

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
