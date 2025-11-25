"""
Note: does not have permission, therefore copy instead of hard link. 
"""
import os 
import shutil 
from pathlib import Path 

PROSYN_DIR = "/orcd/data/chisholm/002/hstor001/bioinfo/projects/25_ProSynTaxDB/ProSynTaxDB_final/genomes/GORG_dark/GORG_dark_pro_and_syn_genomes"
HETS_DIR = "/orcd/data/chisholm/002/hstor001/bioinfo/projects/25_ProSynTaxDB/ProSynTaxDB_final/genomes/GORG_dark/GORG_dark"

def main():
    genome_dir = {
        'ProSynGenomes': PROSYN_DIR,
        'HeterotrophGenomes': HETS_DIR,
    }

    for outdir, genome_dir in genome_dir.items():
        Path(outdir).mkdir(exist_ok=True, parents=True)

        for fpath in Path(genome_dir).glob('*contigs/*.fasta'):
            genome_name = fpath.stem.split('_')[2]

            source = fpath 
            destination = f'{outdir}/{genome_name}.fna'

            try:
                shutil.copy(source, destination)
                # os.link(source, destination)
            except:
                print(f'Error copying genome: {genome_name}')
                # print(f'Error hardlinking genome: {genome_name}')
                continue 


        


main()