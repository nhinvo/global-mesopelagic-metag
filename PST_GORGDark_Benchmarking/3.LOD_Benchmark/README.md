# Different Benchmarking to obtain LOD for Metagenomics 

## Overall Structure of LOD subdirectories
### 1.GenomeSubset:
* Where genome subsetting is done (10 random times)
* Genome subset is then used to generate fmi files 
* Genome subset also used to generate genome files used for read simulation 

## 2.ReadSim:
* Read simulation using mason 

### 3.Classifier:
* Snakemake GORG_AMZ pipeline for simulated read classification 
* All Snakemake instances use the same conda env dir .snakemake_conda_env 

## HetsMisclassification
**Description:** How many hets reads are being misclassified as Pro/Syn 

## ProMisclassification
**Description:** How many Pro reads are being misclassified as Hets/Syn

## SynMisclassification
**Description:** How many Syn reads are being misclassified as Pro/Hets 


# Paths
1. FMI FILE:
    a. /orcd/data/chisholm/002/hstor001/bioinfo/projects/25_ProSynTaxDB/ProSynTaxDB_final/genomes/final_genome_files/ProSynTaxDB_v1.2.fmi
2. NAMES FILE:
    a. /orcd/data/chisholm/002/hstor001/bioinfo/projects/25_ProSynTaxDB/ProSynTaxDB_final/genomes/final_genome_files/final_ProSynTax_names.dmp
3. NODES FILE:
    a. /orcd/data/chisholm/002/hstor001/bioinfo/projects/25_ProSynTaxDB/ProSynTaxDB_final/genomes/final_genome_files/final_ProSynTax_nodes.dmp
4. RAW PROTEIN FILE:
    a. /orcd/data/chisholm/002/hstor001/bioinfo/projects/25_ProSynTaxDB/ProSynTaxDB_final/genomes/final_genome_files/ProSynTaxDB_v1.2.faa


nodes_file: /orcd/data/chisholm/002/hstor001/bioinfo/projects/25_ProSynTaxDB/ProSynTaxDB_final/genomes/final_genome_files/final_ProSynTax_nodes.dmp
names_file: /orcd/data/chisholm/002/hstor001/bioinfo/projects/25_ProSynTaxDB/ProSynTaxDB_final/genomes/final_genome_files/final_ProSynTax_names.dmp