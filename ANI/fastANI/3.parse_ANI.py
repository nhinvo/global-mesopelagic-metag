import pandas as pd 
from pathlib import Path 

METADATA = "../../GenomeDir/genome_metadata.tsv"

def main():
    # import genome metadata 
    metadata_df = pd.read_table(METADATA)
    print(metadata_df)

    # import ANI output 
    df = pd.read_table('data/ANI_output/fastANI.tsv', names=['query', 'reference', 'ANI', 'count of bidirectional fragment mappings', 'total query fragments'])

    # parse to obtain genome name only 
    df['query'] = df['query'].str.split('/').str[-1].str.replace('.fna', '').str.split('_').str[0]
    df['reference'] = df['reference'].str.split('/').str[-1].str.replace('.fna', '').str.split('_').str[0]
    print(df)

    # merge with clade data - query 
    df = pd.merge(
        df, 
        metadata_df.rename(columns={
            'Genome': 'query', 
            'Clade': 'query_clade', 
            'genome_type': 'query_type', 
        }), 
        on=['query'], 
        how='inner', 
    )

    # merge with clade data - reference 
    df = pd.merge(
        df, 
        metadata_df.rename(columns={
            'Genome': 'reference', 
            'Clade': 'reference_clade', 
            'genome_type': 'reference_type', 
        }), 
        on=['reference'], 
        how='inner', 
    )

    df.to_excel('data/fastANI.xlsx', index=False)
    df.to_csv('data/fastANI.tsv', index=False, sep='\t')


    return True


main()