#!/usr/bin/env bash
#SBATCH --job-name=make_db
#SBATCH --time 12:00:00         
#SBATCH -p sched_mit_hill
#SBATCH -c 16
#SBATCH --mem 64000
#SBATCH -o logs/%j.out
#SBATCH -e logs/%j.err

eval "$(conda shell.bash hook)"
conda activate data

echo "$(date): Running script..."

python3 1.prep.py

echo "$(date): Complete script!"