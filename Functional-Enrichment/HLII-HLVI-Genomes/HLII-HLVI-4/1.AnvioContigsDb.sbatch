#!/usr/bin/env bash
#SBATCH --job-name anvio_pangenomics
#SBATCH --time 12:00:00
#SBATCH --partition sched_mit_chisholm
#SBATCH --cpus-per-task 5
#SBATCH --nodes 1  
#SBATCH --ntasks 1  
#SBATCH --mem 5000
#SBATCH --array=2-23
#SBATCH -o logs/%a-%j.out
#SBATCH -e logs/%a-%j.err

date

echo "SLURM Job ID: ${SLURM_JOB_ID}"
echo "Array index number: ${SLURM_ARRAY_TASK_ID} (out of: ${SLURM_ARRAY_TASK_MAX})"
echo "Array Job ID: ${SLURM_ARRAY_JOB_ID}"
echo "CPU Requested/Allocated for task: ${SLURM_CPUS_PER_TASK}"

conda activate anvio-8.0

### INPUT PATHS ### 
# annotation database dir
KEGG_DIR=/orcd/data/chisholm/002/hstor001/nvo/databases/anvio_kegg
COG_DIR=/orcd/data/chisholm/002/hstor001/nvo/databases/anvio_cogs

# obtain path to genome list file 
# genome input: genome name (from genomes.tsv) and path to genome FASTA file  
genome_name=$(sed "${SLURM_ARRAY_TASK_ID}q;d" data/1_AnvioPrep/HLII_genomes.tsv | cut -f1 | tr -d '\r')
GENOME_DIR=data/1_AnvioPrep/HLII_genomes

### OUTPUT PATH ###
FIXED_GENOME_OUTDIR=data/1_AnvioPrep/FixedGenomes
mkdir -p ${FIXED_GENOME_OUTDIR}

OUTDIR=data/1_AnvioPrep/AnvioContigDb
mkdir -p ${OUTDIR}

CYCOGANNOTDIR=data/1_AnvioPrep/CyCogAnnotDir
mkdir -p ${CYCOGANNOTDIR}

GENECALL_DIR=data/1_AnvioPrep/GeneCalls
mkdir -p ${GENECALL_DIR}


### Generate contig database & annotation from genome fasta files ###
echo "$(date): Generating Anvio contig database for: ${genome_name}..."


### 1. CREATE CONTIGS DB AND ANNOTATE ### 
genome_path=${GENOME_DIR}/${genome_name}.fna

# REFORMAT GENOME 
anvi-script-reformat-fasta \
    --simplify-names ${genome_path} \
    -o ${FIXED_GENOME_OUTDIR}/${genome_name}.fasta \
    -l 0

# change genome path to edited/fixed genome file 
genome_path=${FIXED_GENOME_OUTDIR}/${genome_name}.fasta

#MAKE CONTIGS DATABASES 
echo "$(date): Generating anvio contigs-db for: ${genome_name}..."
anvi-gen-contigs-database \
    --contigs-fasta ${genome_path} \
    --project-name MesopelagicPangenomics \
    --num-threads ${SLURM_CPUS_PER_TASK} \
    --output-db-path ${OUTDIR}/${genome_name}.db

#ANNOTATE CONTIGS DATABASES WITH HMM SCAN
echo '$(date): Running HMM scan'
anvi-run-hmms \
    --contigs-db ${OUTDIR}/${genome_name}.db \
    --num-threads ${SLURM_CPUS_PER_TASK} \
    --add-to-functions-table

#SCAN FOR TRNAS IN CONTIGS DATABASES
echo '$(date): Scanning for tRNAs'
anvi-scan-trnas \
    --contigs-db ${OUTDIR}/${genome_name}.db \
    --num-threads ${SLURM_CPUS_PER_TASK}

#ANNOTATE KEGG
echo "$(date): Performing KEGG annotation for: ${genome_name}..."
anvi-run-kegg-kofams \
    --contigs-db ${OUTDIR}/${genome_name}.db \
    --num-threads ${SLURM_CPUS_PER_TASK} \
    --kegg-data-dir ${KEGG_DIR}

#ANNOTATE NCBI COGS
echo "$(date): Performing COG annotation for: ${genome_name}..."
anvi-run-ncbi-cogs \
    --contigs-db ${OUTDIR}/${genome_name}.db \
    --num-threads ${SLURM_CPUS_PER_TASK} \
    --cog-data-dir ${COG_DIR}

#EXPORT GENE CALLS AS PROTEINS IN PREPARATION FOR ANNOTATING WITH EXTERNAL CYCOG6 DATABASE
echo '$(date): Exporting proteins as faa file'
anvi-get-sequences-for-gene-calls \
    --contigs-db ${OUTDIR}/${genome_name}.db \
    --get-aa-sequences \
    --output-file ${CYCOGANNOTDIR}/${genome_name}_genecalls.faa 

# EXPORT GENE CALLS 
echo "$(date): Exporting gene calls..."
anvi-export-gene-calls \
    -c ${OUTDIR}/${genome_name}.db \
    --gene-caller prodigal \
    --skip-sequence-reporting \
    -o ${GENECALL_DIR}/${genome_name}_genecalls.tsv

# EXPORT GENE FUNCTIONS 
echo "$(date): Exporting gene functions..."
anvi-export-functions \
    -c ${OUTDIR}/${genome_name}.db \
    -o ${GENECALL_DIR}/${genome_name}_functions.tsv 
    

echo "$(date): Completed Anvio contig-db generation and annotation!"
conda deactivate
###################################################################
### 2. CYCOG ANNOTATION ### 
conda activate blast-2.16.0
echo '$(date): Annotating CyCOGv6 functions and making table for anvio import'


# PERFORM BLAST 
echo Performing BLASTP on ${genome_name}... 
echo -e "$(date)\n"
blastp \
    -db /orcd/data/chisholm/001/pmberube/databases002/blast/cycog6/CyCOG6 \
    -query ${CYCOGANNOTDIR}/${genome_name}_genecalls.faa \
    -out ${CYCOGANNOTDIR}/${genome_name}_blast.out \
    -evalue 0.000001 \
    -num_threads ${SLURM_CPUS_PER_TASK} \
    -outfmt "6 qseqid sseqid evalue bitscore pident qcovs qcovhsp"

# FILTER 
echo "$(date): Generating ${genome_name}_blast_tophit.out ... "
cat ${CYCOGANNOTDIR}/${genome_name}_blast.out | awk -F "\t" '!seen[$1]++' > ${CYCOGANNOTDIR}/${genome_name}_blast_tophit.out

echo "$(date): Generating ${genome_name}_functionsfile1.txt ..."
cat ${CYCOGANNOTDIR}/${genome_name}_blast_tophit.out | \
    awk 'BEGIN {FS="\t"} ; {OFS="\t"} ; {print $1,$2,$3}' | \
    sed -r 's/\t.+[|]/\tCyCOGv6\t/' | \
    awk 'BEGIN {FS="\t"} ; {OFS="\t"} ; {print $1,$2,$3,$4}' > ${CYCOGANNOTDIR}/${genome_name}_functionsfile1.txt

echo "$(date): Generating ${genome_name}_functionsfile2.txt ..."
echo 'gene_callers_id source accession function e_value' | sed -r 's/ /\t/g' > ${CYCOGANNOTDIR}/${genome_name}_functionsfile2.txt
cat ${CYCOGANNOTDIR}/${genome_name}_functionsfile1.txt >> ${CYCOGANNOTDIR}/${genome_name}_functionsfile2.txt

for CYCOGIID in `cat ${CYCOGANNOTDIR}/${genome_name}_functionsfile1.txt | awk 'BEGIN {FS="\t"} ; {OFS="\t"} ; {print $3}' | sort -u`; do
    CYCOGPRODUCT=$(grep "${CYCOGIID}" data/1_AnvioPrep/cycog6_product_lookup.tsv)
    sed -i -r "s|${CYCOGIID}|${CYCOGPRODUCT}|" ${CYCOGANNOTDIR}/${genome_name}_functionsfile2.txt
done

echo "$(date): Generating ${genome_name}_CyCOGv6_functions.txt ..." 
cat ${CYCOGANNOTDIR}/${genome_name}_functionsfile2.txt > ${CYCOGANNOTDIR}/${genome_name}_CyCOGv6_functions.txt

echo "$(date): completed Blast step for ${genome_name}!"
conda deactivate


#IMPORT CYCOG FUNCTIONS INTO THE CONTIGS DATABASES
conda activate anvio-8.0
echo '$(date): Importing the annotated CyCOGv6 functions into the contigs databases'
anvi-import-functions \
    --contigs-db ${OUTDIR}/${genome_name}.db \
    --input-files ${CYCOGANNOTDIR}/${genome_name}_CyCOGv6_functions.txt

