"""
Create input for analysis of all genomes processed in 1.AnvioContigsDb.sbatch. 
"""
import pandas as pd 
from pathlib import Path 


def main():
    # create output dir
    outdir = f'data/2_AnvioRun' 
    Path(outdir).mkdir(parents=True, exist_ok=True)

    # dir with all .db files 
    db_dir = 'data/1_AnvioPrep/AnvioContigDb'
    
    # list of genomes processed 
    all_genomes = [str(fpath) for fpath in Path(db_dir).glob('*')]

    ## 1. make external_genomes.tsv data ##
    df = pd.DataFrame({'contigs_db_path': all_genomes})

    df['name'] = df['contigs_db_path'].str.split('/').str[-1]
    df['name'] = df['name'].str.replace('.db', '')
    df['name'] = df['name'].str.replace('-', '_')  # replace '-' for anvio 
    df['name'] = df['name'].str.replace('.', '_')  # replace '.' for anvio 

    # remove duplicate 
    df = df.drop_duplicates(subset=['name'], keep='first')

    df[['name', 'contigs_db_path']].to_csv(f'{outdir}/external_genomes.tsv', sep='\t', index=False)

main()