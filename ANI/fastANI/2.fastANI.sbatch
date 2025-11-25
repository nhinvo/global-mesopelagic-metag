#!/usr/bin/env bash
#SBATCH --job-name=fastANI
#SBATCH --time 1-0                         # wall clock limit
#SBATCH -p sched_mit_chisholm               # partition selection
#SBATCH -c 20
#SBATCH -N 1
#SBATCH --mem 250G
#SBATCH -o fastANI-%j.out
#SBATCH -e fastANI-%j.err

# purpose: to perform fastANI on all genomes in GORG_AMZ database

date

eval "$(conda shell.bash hook)"  
conda activate fastani-1.34

outdir=data/ANI_output
mkdir -p ${outdir}

fastANI -v

# inputs
query_list=data/ANI_inputs/fastANI_query_list.txt
reference_list=data/ANI_inputs/fastANI_reference_list.txt

# fastANI
fastANI \
    --threads ${SLURM_CPUS_PER_TASK} \
    --queryList ${query_list} \
    --refList ${reference_list} \
    --output ${outdir}/fastANI.tsv

echo done!
date