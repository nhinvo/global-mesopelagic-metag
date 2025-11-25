# Repository for codes in Global Mesopalagic MetaG 

## Genome Directory   
The folder `GenomeDir/ProGenomes`: 
  - Contains FASTA files of:  
    - Mesopelagic Isolate genomes assembled from PacBio long read sequencing.   
      - Obtained from genome assembly from directory `GenomeAssembly-Snakemake`.  
    - Euphotic high quality complete genomes from IMG.   
  - Genomes from this folder are used in:  
    - ANI analyses: fastANI and pyANI analyses.   
    - Functional/Pathway Enrichment using Anvio.  

The file `GenomeDir/genome_metadata.tsv`:   
  - Maps genome name to clade and group (i.e. "euphotic"/"mesopelagic").  


## PacBio Genome Assembly  
The `GenomeAssembly-Snakemake` directory contains scripts for Snakemake pipeline to assemble PacBio genomes.  

Requirements:  
  - Conda env named "snakemake-7.32.4" with Snakemake v.7.32.4.  

Setup:   
  - Fill out `inputs/samples.tsv` file:     
    - sample: gample/genome name.  
    - bam_path: full path to raw read bam file.  
    - metagenomic: True/False, whether sample is metagenomics.   
  - Fill out `inputs/config.yaml` file:   
    - Edit path to `checkM database` if needed.   
    - Edit path to `GTDB database` if needed.  
    - Edit path to `scratch directory` if needed.  
  - Edit resource specifications in `profile/config.yaml` if needed.   
  - Create `logs/` directory.  

Running:  
  - After completing setup above, run the pipeline using this command: `sbatch run_assembly.sbatch`.  


## ANI Analysis  
ANI analyses are located in `ANI` directory.  

Note: all Python scripts in this folder require the following packages: 
  - pandas 
  - numpy 
  - scipy
  - matplotlib
  - seaborn

### fastANI  
Scripts:   
  - `1.mk_input.py`: creates query and reference list for fastANI.  
    - Note: Both lists contain the same genomes (from `ProGenomes` folders).   
  - `2.fastANI.sbatch`: runs fastANI v.1.34 on the query and reference lists created from script above.  
    - Required: conda environment named "fastani-1.34" with fastANI v1.34 installed.   
  - `3.parse_ANI.py`: parse the output from fastANI for plotting in the next step.   
  - `4.plot_ANI.py`: plot the parsed fastANI output.   

Outputs:  
  - Located in the `data/` directory.  
  - `fastANI.xlsx`: contains fastANI results and genome metadata.   
  - `ANI_clsutermap/` directory: contains plots of fastANI output.   
  

### pyANI  
Scripts:  
  - `1.run_pyANI.sbatch`: script to run pyANI on a folder of genomes.    
    - Note: pyANI needs a profile config file for Snakemake, which is located in `snakemake-profile-name/` directory.  
    - Required: conda environment named "pyani-plus-1.0.0" with pyani-plus v.1.0.0.   
  - `2.plot_ANI.py`: plot results from pyANI.    
  - `3.convert_xlsx.py`: converts results from pyANI into an excel file.   

Outputs:   
  - Located in the `data/` directory.   
  - `ANI_clsutermap/` directory: contains plots of pyANI output.  

## Functional Enrichment of Genomes  
Functional and Pathway Enrichment Analysis for mesopelagic and euphotic genomes using Anvio. Located in `Functional-Enrichment/` directory.   
  - All-Genomes: functional enrichment on all genomes.    
  - HLII-HLVI-Genomes: functional enrichment on HLII genomes only.  

### All Genomes  
Functional enrichment on all genomes in the `All-Genomes/` directory.  

Scripts:  
  - `1.PrepAnvioDb.py`:   
    - 1. Prepares a list of genomes to create Anvio Contigs DB for.  
    - 2. Creates 10 sub-directories for Anvio pangenomics analysis.   
      - 10 random subsets of euphotic genomes. There are more euphotic genomes than mesopelagic, therefore we wanted to subset euphotic genome N down to mesopelagic genomes N before conducting analysis.  
      - Note: the `random_states` variable in this script is to ensure the random subsetting is replicable.   
  - `2.AnvioContigsDb.sbatch`: Creates Anvio contigs Db with gene annotations for all genomes.  
    - Annotations:    
      - `anvi-run-hmms`  
      - `anvi-scan-trnas`  
      - `anvi-run-kegg-kofams`  
      - `anvi-run-ncbi-cogs`   
      - Eggnog mapper  
      - CyCOG6  
    - Requirements:   
      - Conda environment named "anvio-8.0" with Anvio version 8.0 installed.  
      - Conda environment named "eggnog-mapper-2.1.9" with eggnog mapper version 2.1.9 installed.  
      - Conda environment named "blast-2.16.0" with blast v.2.16.0 installed.  
  - `3.PrepPangenomics.py`: create Anvio pangenomics inputs for the 10 genome subsets.   
    - 10 `external_genomes.tsv` files for each subset: contains name and path to contig db for genomes in subset.   
  - `4.PanGenomics.sbatch`: Performs Anvio Pangenomics workflow on genomes from each of the 10 subsets.  
    - Requirements:  
      - Conda environment named "anvio-8.0" with Anvio version 8.0 installed.  
  - `5.pathway_enr.py`: Parse output from Anvio pangenomics workflow.  
    - NOTE: this analysis is INCOMPLETE, more work needed to perform pathway enrichment.  
      - Current script performs enrichment on KEGG module, however, only 20% of genes have KEGG module enrichment.  


Outputs:  
  - Located in the `data/` directory.  
  - `AnvioContigsDb/`: contains inputs for Anvio Contigs Db generation. Also where outputs from `2.AnvioContigsDb.sbatch` would be.  
  - `Anvio_wd/`: contains inputs for `4.PanGenomics.sbatch` (subset genome lists). Where pangenomics analysis outupts would be.  
  - `KEGG/`: KEGG metadata from KEGG REST API and KEGG Module website.  
    - `KEGG_Module_parsed/`: output from `5.pathway_enr.py`.  

### HLII Genomes  
Functional enrichment on HLII genomes in the `HLII-HLVI-Genomes/` directory. Each subfolder HLII-HLVI-X is a subset with random euphotic genomes.  

Scripts: 
  - `1.AnvioContigsDb.sbatch`: Generates Anvio contigs DB with annotations for genomes in subset.     
  - `2.PrepPangenomics.py`: Generates list of inputs for Anvio Pagenomics analysis.  
  - `3.PanGenomics.sbatch`: Performs Anvio pangenomics workflow on genome list.   
  - `5.ParseGeneClusters.py`: Parse Anvio pangenomics outputs.  

Outputs:   
Located in `data/` directory.  
  - `1_AnvioPrep/`:  
    -   `HLII_genomes.tsv`: list of genomes in subset.  
    -   `HLII_genomes/`: directory of FASTA files of genomes in subset.  
  - `2_AnvioRun/`:  
    -  `functional_enrichment/`: outputs from Anvio pangenomics functional enrichment analysis.  


## MetaG Classification using ProSynTax   
Classification of metagenomics samples using a modified version of ProSynTax and its associated workflow located in directory `ProSynTax-classification/`.  
  - ProSynTax-isolate: isolate metaG samples.    
  - ProSynTax-metaG: metaG samples from external sources (e.g. TARA).  

NOTE: classification of metaG reads were done using a modified version of ProSynTax with GORG-Dark SAGs, called ProSynTax-GorgDark.  

Requirements:  
  - Conda env named "snakemake-7.32.4" with Snakemake v.7.32.4.  
  - Names, nodes, and fmi file for ProSynTax-GorgDark dataset. 

Setup:   
  - Fill out `inputs/samples.tsv` file:     
    - sample: sample name.  
    - forward read: path to forward FASTA file.  
    - reverse read: path to reverse FASTA file.  
  - Fill out `inputs/config.yaml` file:   
    - Edit path to `nodes_file` if needed.   
    - Edit path to `names_file` if needed.  
    - Edit path to `fmi_file` if needed.  
    - Edit path to `diamond_file` if needed.  
  - Edit resource specifications in `profile/config.yaml` if needed.   
  - Create `logs/` directory.  

Running:  
  - After completing setup above, run the pipeline using this command: `sbatch run_classify_smk.sbatch`.   


Outputs:  
  - `results/` directories: contains outputs from ProSynTax pipeline.  
    - Note: these files HAVE NOT been filtered based on limit of detection.  
  - `PostSnakemake/data` directories: contains limit of detection filtered outputs from ProSynTax.  

## PCA Analysis  
PCA analysis of metaG gene coverage is located in `PCA-analysis/` directory.  

### Coverage Filtering  
The `1.coverage-smk/` directory contains Snakemake pipeline to obtain cyCOG6 read coverage of metaG samples that passed LOD filtering.   

Workflow:  
  - Raw reads are quality trimmed using bbduk from bbtools suite.  
  - Classify trimmed reads using Kaiju and ProSynTax-GorgDark version.  
  - Extract reads classified as "Prochlorococcus".  
  - Blast Prochlorococcus reads against CyCOG6 proteins.  
  - Parse blast output to obtain SCCG coverage.  

### PCA Analysis  
The `2.pca-analysis/` directory contains scripts for PCA analysis of metaG samples that passed 5X SCCG coverage filtering.   

Scripts:  
  - `1.coverage_filtering.py`: remove metaG samples from coverage analysis with <5X SCCG coverage.  
  - `2.subsetting-and-normalization.py`: subet read counts and Z-score normalize gene coverage.  
    1. Import and process read counts: obtain read counts for all samples and obtain lowest read count for each clade.  
    2. For each clade: 
       1. Subset reads down to the lowest count of that clade 10 times.  
       2. Normalize blast output and obtain mean across 10 subsets.  
  - `3.pca-and-plot.py`: Perform PCA on mean normalized reads from all clades and plot PCA results.  
  - `4.parse_loadings.py`: Obtains PCA loadings, performs mannwhitneyu test on gene coverage, and merge with Anvio pangenomics outputs.     

Outputs: 
Located in `data/` directory: 
  - `loadings/` and `loadings_xlsx/`: PC loadings for each cycog in each dataset.  
  - `normalized_coverage_filtered.tsv` & `normalized_coverage_filtered.xlsx`: list of samples that passed SCCG filtering.  
  - `normalized_coverage_sample/`: directory containing normalized cycog coverage for each clade.  
  - `read_count.tsv`: read count for each file that passed SCCG filtering.  
  - `plots/`: directory of PCA plots.  

## GORG-Dark Benchmarking  
Located in `PST_GORGDark_Benchmarking/` directory. 
  - `1.ObtainGenomes/`: directory with scripts to obtain genomes for benchmarking.    
  - `2.PrepGenomeDB/`: directory with scripts to prepare genome FASTA files for read simulation using mason2.   
  - `3.LOD_Benchmark/`: directory with scripts to:  
    - Subset genomes randomly 80/20 split.  
    - Simulate reads based on genomes from the 20% subset.  
    - Classify reads generated from simulation.  
  - `4.LOD_Parse/`: scripts to parse classification results from read simulation.  