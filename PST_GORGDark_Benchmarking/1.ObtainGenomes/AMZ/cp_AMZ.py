"""
Purpose: to copy AMZ genomes from James 
"""
import pandas as pd 
from pathlib import Path
from itertools import chain
import shutil 

AMZ_DIR = "/pool001/jmullet/AMZ_Prochlorococcus/AMZ_summary_files"
NAME_MAPPING = "data/imgoid_name_lookup.txt"

def main():
    genome_outdir = Path("ProSynGenomes")
    genome_outdir.mkdir(parents=True, exist_ok=True)

    # df that converts fasta file name to genome name 
    df = pd.read_table(NAME_MAPPING, names=['file_name', 'genome_name'], dtype={'file_name': str})
    mapping_dict = df.set_index('file_name')['genome_name'].to_dict()

    for fpath in Path(AMZ_DIR).glob('*/*.fna'):
        fname = fpath.name 

        # ignore other files that also end in .fna
        if '.genes.' in fname or '.intergenic.' in fname:
            continue 
        
        # copy file 
        file_name = fpath.stem
        genome_name = mapping_dict[file_name]  # convert file name to genome name

        destination = f'{genome_outdir}/{genome_name}.fna'

        try:
            shutil.copy(fpath, destination)
        except:
            print(f'Error copying: {genome_name}')


if __name__ == "__main__":
    main()