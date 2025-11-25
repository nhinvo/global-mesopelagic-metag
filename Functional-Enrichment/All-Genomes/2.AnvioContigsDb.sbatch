#!/usr/bin/env bash
#SBATCH --job-name anvio_pangenomics
#SBATCH --time 12:00:00
#SBATCH --partition sched_mit_chisholm
#SBATCH --cpus-per-task 5
#SBATCH --nodes 1  
#SBATCH --ntasks 1  
#SBATCH --mem 20000
#SBATCH --array=1-77%5  # NOTE: adjust array max if more genomes were added to analysis 
#SBATCH -o logs/contigsdb-%a-%j.out
#SBATCH -e logs/contigsdb-%a-%j.err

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

# genome input: genome name (from genomes.tsv) and path to genome FASTA file  
genome_name=$(sed "${SLURM_ARRAY_TASK_ID}q;d" data/AnvioContigsDb/genomes.tsv | cut -f1 | tr -d '\r')
GENOME_DIR=../GenomeDir/ProGenomes

### OUTPUT PATH ###
# dir for Anvio Contigs DB 
OUTDIR=data/AnvioContigsDb/AnvioContigDb
mkdir -p ${OUTDIR}

# dir for fixed FASTA format for genomes (required by Anvio)
FIXED_GENOME_OUTDIR=data/AnvioContigsDb/FixedGenomes
mkdir -p ${FIXED_GENOME_OUTDIR}

# dir for extracted protein sequences - for eggnog and cycog external annotations 
AADIR=data/AnvioContigsDb/AminoAcidSequences
mkdir -p ${AADIR}

# dir for Cycog annotations 
CYCOGANNOTDIR=data/AnvioContigsDb/CyCogAnnotDir
mkdir -p ${CYCOGANNOTDIR}

# eggnog output dir 
EGGNOG_OUTDIR=data/AnvioContigsDb/EggnogDir
mkdir -p ${EGGNOG_OUTDIR}

###################################################################
### CREATE CONTIGS DB AND ANNOTATE ### 
genome_path=${GENOME_DIR}/${genome_name}.fna
echo "$(date): Generating Anvio contig database for genome: ${genome_name}..."

# REFORMAT GENOME FOR ANVIO 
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
    --output-file ${AADIR}/${genome_name}_genecalls.faa 
    
echo "$(date): Completed Anvio contig-db generation and annotation!"
conda deactivate


###################################################################
### EGGNOG MAPPER ### 
conda activate eggnog-mapper-2.1.9
echo "$(date): Performing eggnog mapper for: ${genome_name}..."

# RUN EGGNOG MAPPER 
emapper.py \
    -i ${AADIR}/${genome_name}_genecalls.faa \
    --cpu ${SLURM_CPUS_PER_TASK} \
    -o ${EGGNOG_OUTDIR}/${genome_name} \
    --override

echo "$(date): Completed eggnog mapper!"
conda deactivate

# IMPORT EGGNOG OUTPUT INTO ANVIO ### 
conda activate anvio-8.0
echo "$(date): Importing eggnog mapper annotations into anvio..."

anvi-script-run-eggnog-mapper \
    --contigs-db ${OUTDIR}/${genome_name}.db \
    --annotation ${EGGNOG_OUTDIR}/${genome_name}.emapper.annotations \
    --use-version 2.1.9

echo "$(date): Eggnog import to Anvio complete!"


###################################################################
### CYCOG ANNOTATION ### 
# NOTE: codes from Paul 
conda activate blast-2.16.0
echo '$(date): Annotating CyCOGv6 functions and making table for anvio import'

# PERFORM BLAST 
echo "$(date): Performing BLASTP on ${genome_name}..." 
blastp \
    -db /orcd/data/chisholm/001/pmberube/databases002/blast/cycog6/CyCOG6 \
    -query ${AADIR}/${genome_name}_genecalls.faa \
    -out ${CYCOGANNOTDIR}/${genome_name}_blast.out \
    -evalue 0.000001 \
    -num_threads ${SLURM_CPUS_PER_TASK} \
    -outfmt "6 qseqid sseqid evalue bitscore pident qcovs qcovhsp"

# FILTER 
echo "$(date): Generating ${genome_name}_blast_tophit.out ..." 
cat ${CYCOGANNOTDIR}/${genome_name}_blast.out | awk -F "\t" '!seen[$1]++' > ${CYCOGANNOTDIR}/${genome_name}_blast_tophit.out

echo "$(date): Generating ${genome_name}_functionsfile1.txt ..."
cat ${CYCOGANNOTDIR}/${genome_name}_blast_tophit.out | \
    awk 'BEGIN {FS="\t"} ; {OFS="\t"} ; {print $1,$2,$3}' | \
    sed -r 's/\t.+[|]/\tCyCOGv6\t/' | \
    awk 'BEGIN {FS="\t"} ; {OFS="\t"} ; {print $1,$2,$3,$4}' > ${CYCOGANNOTDIR}/${genome_name}_functionsfile1.txt

echo "$(date): Generating ${genome_name}_functionsfile2.txt..."
echo 'gene_callers_id source accession function e_value' | sed -r 's/ /\t/g' > ${CYCOGANNOTDIR}/${genome_name}_functionsfile2.txt
cat ${CYCOGANNOTDIR}/${genome_name}_functionsfile1.txt >> ${CYCOGANNOTDIR}/${genome_name}_functionsfile2.txt

for CYCOGIID in `cat ${CYCOGANNOTDIR}/${genome_name}_functionsfile1.txt | awk 'BEGIN {FS="\t"} ; {OFS="\t"} ; {print $3}' | sort -u`; do
    CYCOGPRODUCT=$(grep "${CYCOGIID}" data/AnvioContigsDb/cycog6_product_lookup.tsv)
    sed -i -r "s|${CYCOGIID}|${CYCOGPRODUCT}|" ${CYCOGANNOTDIR}/${genome_name}_functionsfile2.txt
done

echo "$(date): Generating ${genome_name}_CyCOGv6_functions.txt..."
cat ${CYCOGANNOTDIR}/${genome_name}_functionsfile2.txt > ${CYCOGANNOTDIR}/${genome_name}_CyCOGv6_functions.txt

echo "$(date): Completed Blast step for ${genome_name}!"
conda deactivate

#IMPORT CYCOG FUNCTIONS INTO THE CONTIGS DATABASES
conda activate anvio-8.0
echo '$(date): Importing the annotated CyCOGv6 functions into the contigs databases'
anvi-import-functions \
    --contigs-db ${OUTDIR}/${genome_name}.db \
    --input-files ${CYCOGANNOTDIR}/${genome_name}_CyCOGv6_functions.txt


# ALL STEPS COMPLETED
echo "$(date): All steps completed for: ${genome_name}!"
conda deactivate