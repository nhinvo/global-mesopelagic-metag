#!/usr/bin/env bash
#SBATCH --job-name=classify-smk
#SBATCH --time 20-0                        
#SBATCH --partition sched_mit_chisholm              
#SBATCH --cpus-per-task 1                                
#SBATCH -o logs/%j.out
#SBATCH -e logs/%j.err

conda activate snakemake-7.32.4

snakemake --profile profile 
