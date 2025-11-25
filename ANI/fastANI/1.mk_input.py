"""
Purpose: to make a list of reference genome for fastANI to map 
Pro genomes against. 
"""
import os
import numpy as np 
import pandas as pd 
from pathlib import Path 

# dir with pro genomes 
GENOME_OUTDIR = "../../GenomeDir/ProGenomes/"


def create_input(dir_path, fname):
    """
    """
    with open(f'data/ANI_inputs/{fname}', 'w') as file:
        for fpath in Path(dir_path).glob('*.fna'):
            fpath = str(fpath)
            file.write(f'{fpath}\n')    


def main():
    # make output dir 
    Path('data/ANI_inputs').mkdir(exist_ok=True, parents=True)
    Path(GENOME_OUTDIR).mkdir(parents=True, exist_ok=True)

    # 1. Create reference list file for fastANI 
    create_input(GENOME_OUTDIR, 'fastANI_query_list.txt')
    create_input(GENOME_OUTDIR, 'fastANI_reference_list.txt')


main()