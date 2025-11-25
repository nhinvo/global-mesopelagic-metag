"""
Purpose: to hardlink het genomes to het dir and Pro/Syn genomes to ProSyn dir 
"""
import os 
import pandas as pd 
from pathlib import Path 

HET_LIST = "data/classification_db_info/GORG-Tropics_heterotroph_genomes.txt"
GENOME_DIR = "genomes"

def main():
    # obtain a list of het genome name (e.g. "AG-313-D02")
    hets_genomes = pd.read_csv(HET_LIST, names=['id'])['id'].values.tolist()

    for fpath in Path(GENOME_DIR).glob('*.fasta'):
        genome_name = fpath.stem

        outdir = 'HeterotrophGenomes' if genome_name in hets_genomes else 'ProSynGenomes'
        Path(outdir).mkdir(exist_ok=True)

        source = fpath 
        destination = f'{outdir}/{genome_name}.fna'

        try:
            os.link(source, destination)
        except:
            print(f'Error hardlinking genome: {genome_name}')
            continue 

main()