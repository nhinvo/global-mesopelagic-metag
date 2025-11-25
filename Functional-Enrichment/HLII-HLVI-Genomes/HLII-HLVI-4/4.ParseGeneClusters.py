import os
import pandas as pd 
from pathlib import Path 


CLUSTER = "data/2_AnvioRun/SUMMARY/HLII_gene_clusters_summary.txt"
GENOMES = "data/2_AnvioRun/samples.tsv"


def main():
    # import genome data 
    genome_df = pd.read_table(GENOMES)

    # if output doesn't already exist - parse raw data 
    df = pd.read_table(CLUSTER)[['genome_name', 'CyCOGv6_ACC']]
    df = df.rename(columns={
        'CyCOGv6_ACC': 'cycog_iid', 
        'genome_name': 'name', 
    })
    df = pd.merge(df, genome_df, on=['name'], how='inner')

    #  group by cycog and combine list of genomes 
    groups = df.groupby(['cycog_iid', 'type'])

    data = {
        'cycog_iid': [], 
        'type': [], 
        'genome_names': []
    }

    for index, gdf in groups:
        genomes = gdf['name'].unique()
        genomes = ', '.join(genomes)

        data['cycog_iid'].append(index[0])
        data['type'].append(index[1])
        data['genome_names'].append(genomes)

    df = pd.DataFrame(data)

    df = df.pivot(
        index='cycog_iid', 
        columns='type', 
        values='genome_names', 
    ).reset_index().rename_axis(None, axis=1)

    df = df.rename(columns={
        'euphotic': 'euphotic_genomes', 
        'mesopelagic': 'mesopelagic_genomes', 
    })

    out_fpath = 'data/2_AnvioRun/SUMMARY/genome_cluster.tsv'
    df.to_csv(out_fpath, sep='\t', index=False)

    return False 



main()