#!/usr/bin/env bash
#SBATCH --job-name=4-classify-smk
#SBATCH --time 2-0
#SBATCH -p sched_mit_chisholm               # partition selection
#SBATCH -c 1                                # tasks (essentially threads)
#SBATCH -o logs/%j.out
#SBATCH -e logs/%j.err

eval "$(conda shell.bash hook)"
conda activate snakemake

snakemake --profile profile 
