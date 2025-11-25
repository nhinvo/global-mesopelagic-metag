#!/bin/bash
#SBATCH -p newnodes
#SBATCH --job-name=6-readsim
#SBATCH --nodes=1        
#SBATCH --cpus-per-task 15
#SBATCH --mem 60000
#SBATCH --time=12:00:00
#SBATCH --array=1,5,6,8,9  # 1-10%10
#SBATCH -o logs/%a-%j.out
#SBATCH -e logs/%a-%j.err

date

echo "SLURM Job ID: ${SLURM_JOB_ID}"
echo "Array index number: ${SLURM_ARRAY_TASK_ID} (out of: ${SLURM_ARRAY_TASK_MAX})"
echo "Array Job ID: ${SLURM_ARRAY_JOB_ID}"
echo "CPU Requested/Allocated for task: ${SLURM_CPUS_PER_TASK}"

eval "$(conda shell.bash hook)"
conda activate data

date
srun python3 simulate_reads.py ${SLURM_ARRAY_TASK_ID} ${SLURM_CPUS_PER_TASK}
date