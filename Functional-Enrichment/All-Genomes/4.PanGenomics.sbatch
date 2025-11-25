#!/usr/bin/env bash
#SBATCH --job-name anvio_pangenomics
#SBATCH --time 2-0 
#SBATCH --partition sched_mit_chisolm  # name of compute partition 
#SBATCH --cpus-per-task 10  # number of CPUS to request per array job
#SBATCH --nodes 1  
#SBATCH --ntasks 1  
#SBATCH --mem 50G
#SBATCH --array=1-10%10
#SBATCH -o logs/%a-%j.out
#SBATCH -e logs/%a-%j.err

# Example command to view Anvio Pangenome Output
# anvi-display-pan -g *GENOMES* -p */*-PAN.db

##########################################################################################
eval "$(conda shell.bash hook)"
conda activate anvio-8.0

date

echo "$(date): SLURM Job ID: ${SLURM_JOB_ID}"
echo "$(date): Array index number: ${SLURM_ARRAY_TASK_ID} (out of: ${SLURM_ARRAY_TASK_MAX})"
echo "$(date): Array Job ID: ${SLURM_ARRAY_JOB_ID}"
echo "$(date): CPU Requested/Allocated for task: ${SLURM_CPUS_PER_TASK}"

##########################################################################################
### INPUT PATHS ### 
KEGG_DIR=/orcd/data/chisholm/002/hstor001/nvo/databases/anvio_kegg
COG_DIR=/orcd/data/chisholm/002/hstor001/nvo/databases/anvio_cogs

# obtain path to project dir 
dir_path=$(realpath data/Anvio_wd/* | sed -n ${SLURM_ARRAY_TASK_ID}p)
run_name=$(basename "$dir_path")  # obtain project name (genome name) from path 
echo "$(date): Performing Anvio Pangenomics on ${run_name} in folder ${dir_path}..." 

##########################################################################################
### Generate genome storage ###
echo "$(date): Generating Anvio genome storage..."

# if genome storage file doesn't already exists, execute command 
if ! [ -e "${dir_path}/${run_name}-GENOMES.db" ]; then
    anvi-gen-genomes-storage \
        --external-genomes ${dir_path}/external_genomes.tsv \
        --output-file ${dir_path}/${run_name}-GENOMES.db
fi

echo "$(date): Completed genome storage generation"

##########################################################################################
### Running the pangenome analysis ### 
echo "$(date): Performing Anvio Pangenome Analysis..."

# if pangenome database output doesn't already exist, execute command 
if ! [ -e "${dir_path}/${run_name}/${run_name}-PAN.db" ]; then
    anvi-pan-genome \
        -g ${dir_path}/${run_name}-GENOMES.db \
        --project-name ${run_name} \
        --output-dir ${dir_path}/${run_name} \
        --num-threads ${SLURM_CPUS_PER_TASK} \
        --use-ncbi-blast
fi

echo "$(date): Completed Anvio Pangenome Analysis"

##########################################################################################
### Adding ANI analysis ### 
echo "$(date): Performing fastANI..."

# if ANI output directory doesn't already exist, execute command 
if ! [ -d "${dir_path}/ANI" ]; then
    anvi-compute-genome-similarity \
        --external-genomes ${dir_path}/external_genomes.tsv \
        --pan-db ${dir_path}/${run_name}/${run_name}-PAN.db \
        --num-threads ${SLURM_CPUS_PER_TASK} \
        --log-file logs/ANI_${run_name}.err \
        --output-dir ${dir_path}/ANI
fi


echo "$(date): Completed fastANI"

####################################################################################
## Pan Summary ## 
echo "$(date): Performaing Pan Summary "
if ! [ -e "${dir_path}/SUMMARY/${run_name}_gene_clusters_summary.txt" ]; then
    anvi-script-add-default-collection \
        -p ${dir_path}/${run_name}/${run_name}-PAN.db

    anvi-summarize \
        -p ${dir_path}/${run_name}/${run_name}-PAN.db \
        -g ${dir_path}/${run_name}-GENOMES.db \
        -C DEFAULT \
        -o ${dir_path}/SUMMARY

    gunzip ${dir_path}/SUMMARY/${run_name}_gene_clusters_summary.txt.gz
fi 

####################################################################################
### Functional Enrichment ### 
echo "$(date): Performing computational enrichment..."
functional_enrichment_dir=${dir_path}/functional_enrichment
mkdir ${functional_enrichment_dir}

if ! [ -e "${functional_enrichment_dir}/enriched-COG20_FUNCTION.tsv" ]; then
    # add mesopelagic/euphotic data to samples 
    echo Adding Miscs layer data 
    anvi-import-misc-data \
        ${dir_path}/samples.tsv \
        -p ${dir_path}/${run_name}/${run_name}-PAN.db \
        --target-data-table layers

    # functional enrichment 
    anvi-compute-functional-enrichment-in-pan \
        -p ${dir_path}/${run_name}/${run_name}-PAN.db \
        -g ${dir_path}/${run_name}-GENOMES.db \
        --category-variable type \
        --annotation-source COG20_FUNCTION \
        --output-file ${functional_enrichment_dir}/enriched-COG20_FUNCTION.tsv

    anvi-compute-functional-enrichment-in-pan \
        -p ${dir_path}/${run_name}/${run_name}-PAN.db \
        -g ${dir_path}/${run_name}-GENOMES.db \
        --category-variable type \
        --annotation-source KOfam \
        --output-file ${dirfunctional_enrichment_dir_path}/enriched-KOfam.tsv

    anvi-compute-functional-enrichment-in-pan \
        -p ${dir_path}/${run_name}/${run_name}-PAN.db \
        -g ${dir_path}/${run_name}-GENOMES.db \
        --category-variable type \
        --annotation-source KEGG_BRITE \
        --output-file ${functional_enrichment_dir}/enriched-KEGG_BRITE.tsv

    anvi-compute-functional-enrichment-in-pan \
        -p ${dir_path}/${run_name}/${run_name}-PAN.db \
        -g ${dir_path}/${run_name}-GENOMES.db \
        --category-variable type \
        --annotation-source KEGG_Module \
        --output-file ${functional_enrichment_dir}/enriched-KEGG_Module.tsv

    anvi-compute-functional-enrichment-in-pan \
        -p ${dir_path}/${run_name}/${run_name}-PAN.db \
        -g ${dir_path}/${run_name}-GENOMES.db \
        --category-variable type \
        --annotation-source CyCOGv6 \
        --output-file ${functional_enrichment_dir}/enriched-CyCOGv6.tsv \
        --functional-occurrence-table-output ${functional_enrichment_dir}/FO_enriched-CyCOGv6.tsv
        
fi 

echo "$(date): Completed functional enrichment!" 

####################################################################################
### Obtain Gene Cluster Data ### 
echo "$(date): Extracting gene clusters..." 

# obtain sequences for gene clusters
mkdir -p ${dir_path}/gene_clusters

if ! [ -e "${dir_path}/gene_clusters/gene_clusters.txt" ]; then
    anvi-get-sequences-for-gene-clusters \
        --force-overwrite \
        --genomes-storage ${dir_path}/${run_name}-GENOMES.db \
        --pan-db ${dir_path}/${run_name}/${run_name}-PAN.db \
        --output-file ${dir_path}/gene_clusters/gene_clusters.fasta \

    # remove sequences, keep headers only 
    grep '>' ${dir_path}/gene_clusters/gene_clusters.fasta > ${dir_path}/gene_clusters/gene_clusters.txt
fi 

conda deactivate
