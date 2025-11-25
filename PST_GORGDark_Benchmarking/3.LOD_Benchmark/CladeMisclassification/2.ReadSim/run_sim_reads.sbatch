#!/bin/bash
#SBATCH -p sched_mit_hill   
#SBATCH --job-name=9-readsim
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH -c 15
#SBATCH --mem=60000
#SBATCH --time=12:00:00
#SBATCH --array=1-10%10
#SBATCH -o logs/fmi-subset.%a.%j.out
#SBATCH -e logs/fmi-subset.%a.%j.err

echo "SLURM Job ID: ${SLURM_JOB_ID}"
echo "CPU Requested/Allocated for task: ${SLURM_CPUS_PER_TASK}"

eval "$(conda shell.bash hook)"
conda activate data

date
srun python3 simulate_reads.py ${SLURM_ARRAY_TASK_ID} ${SLURM_CPUS_PER_TASK}
date