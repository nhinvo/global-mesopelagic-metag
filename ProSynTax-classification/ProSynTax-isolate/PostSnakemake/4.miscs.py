import pandas as pd 
from pathlib import Path 


def main():
    df = pd.read_table('data/LOD_filtering/normalized_counts.tsv')

    df = df[df['genus'] == 'Prochlorococcus']

    sample_groups = df.groupby(['sample_name'])
    dfs = [] 
    for index, sdf in sample_groups:
        total_ge = sdf['genome_equivalents'].sum()
        sdf['relative_genome_equivalents'] = df['genome_equivalents'] / total_ge * 100 
        dfs.append(sdf)

    df = pd.concat(dfs)
    df.to_excel('data/LOD_filtering/normalized_counts.xlsx', index=False)


main()