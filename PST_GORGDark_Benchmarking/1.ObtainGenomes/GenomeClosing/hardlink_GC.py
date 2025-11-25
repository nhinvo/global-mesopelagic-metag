import os
import pandas as pd 
from pathlib import Path 

GENOME_DIR = "/orcd/data/chisholm/002/hstor001/bioinfo/projects/25_ProSynTaxDB/ProSynTaxDB_final/genomes/genome_closing/genome_closings/nucleotides/genome_closings/ncbi_dataset/data"
METADATA_TSV = 'GC_NCBI.tsv'

def main():
    df = pd.read_table(METADATA_TSV)

    # rows are duplicated - obtain rows with accession that matches folder name 
    df = df[df['Assembly Accession'].str.startswith('GCF')]

    # obtain strain/genome name 
    df['Genome'] = df['Organism Name'].str.replace('MIT ', 'MIT')
    df['Genome'] = df['Genome'].str.replace('WH ', 'WH')
    df['Genome'] = df['Genome'].str.replace('CCMP1986', 'MED4')
    df['Genome'] = df['Genome'].str.split(' ').str[-1]

    # obtain genus 
    df['Group'] = df['Organism Name'].str.split(' ').str[0]

    # convert non-pro/syn into "Heterotroph"
    df.loc[
        ~df['Group'].str.contains(
            'Prochlorococcus|Synechococcus', regex=True
        ), 'Group'
    ] = 'Heterotroph'

    # remove contaminated genomes
    match_list = [
        'MIT1205', 
        'MIT1304', 
        'MIT0601', 
        'MITS9509', 
        'SS51', 
        'MED4', 
    ]
    match_list = '|'.join(match_list)
    df = df[~df['Genome'].str.contains(match_list, regex=True)]

    # save df 
    df.to_csv('GC_NCBI_edited.tsv', sep='\t', index=False)

    # convert df to dict 
    df = df.set_index('Assembly Accession')
    genome_mapping_dict = df['Genome'].to_dict()
    group_mapping_dict = df['Group'].to_dict()

    # hard link genomes 
    for fpath in Path(GENOME_DIR).glob('*/*.fna'):
        accession = fpath.parent.name 
        genome_name = genome_mapping_dict[accession]
        group = group_mapping_dict[accession]

        outdir = 'ProSynGenomes' if 'coccus' in group else 'HeterotrophGenomes'
        Path(outdir).mkdir(exist_ok=True)

        source = fpath 
        destination = f'{outdir}/{genome_name}.fna'

        try:
            os.link(source, destination)
        except:
            print(f'Error hardlinking genome: {genome_name}')
            continue 
            



main()