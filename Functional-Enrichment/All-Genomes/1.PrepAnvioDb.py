"""
Purpose: 
    1. To create list of genomes for script: 2.AnvioContigsDb.sbatch
    2. To create "Anvio_wd" with 10 sub-folders for 10 different Anvio runs 
        - Each run = a different random euphotic genome subset 
"""
import os
import pandas as pd 
from pathlib import Path 

GENOME_METADATA = "../GenomeDir/genome_metadata.tsv"
OUTDIR_PREFIX = "data/Anvio_wd/Anvio_subset"

def main():
    # import df with cols: [Genome	Clade	genome_type]
    df = pd.read_table(GENOME_METADATA)

    # 1. make genomes.tsv file for 2.AnvioContigsDb.sbatch
    df[['Genome']].to_csv('data/AnvioContigsDb/genomes.tsv', sep='\t', index=False, header=False)

    # 2. create 10 sub-directories for 10 subsets 
    # split genome df into meso and euphotic rows 
    edf = df[df['genome_type'] == 'euphotic'].copy()
    mdf = df[df['genome_type'] == 'mesopelagic'].copy()

    # create dir for 10 subsets 
    random_states = [31,44,56,77,99,104,134,141,156,187]
    for i, random_state in enumerate(random_states):
        i+=1  # start at 1 instead 

        # create output dir 
        anvio_wd = f'{OUTDIR_PREFIX}{i}'
        Path(anvio_wd).mkdir(exist_ok=True, parents=True)

        # subset euphotic df to be the same length as mesopelagic df 
        subset_edf = edf.sample(
            n=len(mdf), 
            random_state=int(random_state), 
        )

        # combine subset euphotic df with meso df 
        df = pd.concat([subset_edf, mdf])[['Genome', 'genome_type']]

        # rename column for Anvio 
        df = df.rename(columns={'Genome': 'name', 'genome_type': 'type'})

        # save subset df 
        df.to_csv(f'{anvio_wd}/samples.tsv', sep='\t', index=False)    



main()