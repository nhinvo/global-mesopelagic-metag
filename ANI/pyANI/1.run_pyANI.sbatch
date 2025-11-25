#!/bin/sh
#SBATCH --job-name pyANI 
#SBATCH --time 5-0 
#SBATCH -p sched_mit_chisholm 
#SBATCH -c 1
#SBATCH -N 1 
#SBATCH --mem 100G 
#SBATCH -o logs/log-%j.out
#SBATCH -e logs/log-%j.err

eval "$(conda shell.bash hook)"
conda activate pyani-plus-1.0.0

export SNAKEMAKE_PROFILE=$PWD/snakemake-profile-name

pyani-plus anib \
    ../GenomeDir/ProGenomes/ \
    --database pro_genomes.db \
    --create-db --name "pro_genomes" \
    --executor slurm \
    --debug 