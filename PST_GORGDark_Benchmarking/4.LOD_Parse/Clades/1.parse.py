"""
"""
import re
import os
import pandas as pd 
from pathlib import Path 

KAIJU_OUTDIR = "/orcd/data/chisholm/002/hstor001/nvo/projects/25_PST_GORGDark_Benchmarking/3.LOD_Benchmark/9-CladeMisclassification/3.Classifier/scratch/classified_kaiju_read_output"

def process_kaiju_name(fpath):
    """
    """
    # sample metadata 
    fname = fpath.stem 
    subset = fname.split('_')[1]
    sname = fname.split('_')[2]

    # import classification from kaiju name 
    df = pd.read_table(fpath, names=['status', 'read_name', 'taxon_id', 'full_taxon'])
    df = df[['read_name', 'full_taxon']]

    # parse read name to obtain clade 
    df['read_name'] = df['read_name'].str.replace(r'\d+', '', regex=True)  # remove trailing number 
    df['read_name'] = df['read_name'].str.replace('simulated_', '')

    # True if read_name in taxon else False 
    df['true_positive'] = df.apply(lambda row: str(row['read_name']) in str(row['full_taxon']), axis=1)

    # group by read name and obtain counts of true positive 
    groups = df.groupby(['read_name'])

    data = {
        'clade': [], 
        'true_positive': [], 
        'false_negative': [], 
        'total': [], 
    }

    for index, df in groups:
        data['clade'].append(index[0])
        data['true_positive'].append(len(df[df['true_positive'] == True]))
        data['false_negative'].append(len(df[df['true_positive'] == False]))
        data['total'].append(len(df))

    # combine data 
    df = pd.DataFrame(data)
    df['subset'] = subset
    df['sample'] = sname 

    return df 


def import_classification_stats(KAIJU_OUTDIR):
    """
    """
    dfs = []
    for fpath in Path(KAIJU_OUTDIR).glob('*names.out'):
        df = process_kaiju_name(fpath)
        dfs.append(df)

    df = pd.concat(dfs)
    
    df.to_csv('data/parsed_kaiju_name.tsv', sep='\t', index=False)

def main():
    Path('data').mkdir(exist_ok=True)  # make output dir 

    # obtain raw data
    import_classification_stats(KAIJU_OUTDIR)

if __name__ == '__main__':
    main()