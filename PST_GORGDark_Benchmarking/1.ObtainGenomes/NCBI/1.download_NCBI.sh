#!/bin/bash
#SBATCH --job-name=ncbi_download
#SBATCH --time 12:00:00                        # wall clock limit
#SBATCH -p sched_mit_chisholm               # partition selection
#SBATCH -n 2                                # tasks (essentially threads)
#SBATCH --mem=5G

# Script from James - 02/21/24
# /nfs/chisholmlab001/jmullet/tools/ncbi_data_downloads/download_genomes.sh
# /nfs/chisholmlab001/jmullet/tools/ncbi_data_downloads/missing_genomes.lst

eval "$(conda shell.bash hook)"
conda activate ncbi_datasets

# Specify the input file and output directory
input_file="../missing_genomes.lst"
genome_outdir="genomes"
mkdir -p ${genome_outdir}

cd ${genome_outdir}

# Loop through each BioSample identifier in the input file
while IFS= read -r biosample_id
do
    datasets download genome accession "${biosample_id}" --include genome --filename ${biosample_id}.zip
    unzip ${biosample_id}.zip
done < "$input_file"