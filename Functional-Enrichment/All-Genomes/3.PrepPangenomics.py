"""
Create input for analysis of all genomes processed in 1.ContigDbPrep. 
"""
import pandas as pd 
from pathlib import Path 

# dir with all contigs.db files 
DB_DIR = "data/AnvioContigsDb/AnvioContigDb"


def import_all_contigsdb_paths():
    """
    """
    # list of genomes processed 
    all_genomes = [str(fpath) for fpath in Path(DB_DIR).glob('*')]

    ## 1. make external_genomes.tsv data ##
    df = pd.DataFrame({'contigs_db_path': all_genomes})

    df['name'] = df['contigs_db_path'].str.split('/').str[-1]
    df['name'] = df['name'].str.replace('.db', '')
    df['name'] = df['name'].str.replace('-', '_')  # replace '-' for anvio 
    df['name'] = df['name'].str.replace('.', '_')  # replace '.' for anvio 

    # remove duplicate 
    df = df.drop_duplicates(subset=['name'], keep='first')

    df[['name', 'contigs_db_path']]

    return df 


def main():
    # obtain df with paths to all contigs.db
    df = import_all_contigsdb_paths()
    print(df)

    # filter df for genomes in each subset analysis 
    for fpath in Path('data/Anvio_wd').glob('*/samples.tsv'):
        # import and filter genomes for this subset 
        genomes = pd.read_table(fpath)['name'].values.tolist()
        subset_df = df[df['name'].isin(genomes)].copy()

        # obtain parent dir to save output 
        outdir = fpath.parent
        subset_df[['name', 'contigs_db_path']].to_csv(f'{outdir}/external_genomes.tsv', sep='\t', index=False)

main()