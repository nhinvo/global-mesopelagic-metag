"""
Purpose: to create samples.tsv for files in given file list. 

Note: 
    - Aug25_samples_for_PCA_plots.txt: came from Allison metaG Google Sheets
"""
import pandas as pd 
from pathlib import Path 
import numpy as np

FILE_LIST = 'Aug25_samples_for_PCA_plots.txt'
FILE_PREFIX = "/orcd/data/chisholm/002/hstor001/bioinfo/projects/24_metaG_deep_analysis/raw_data/raw_LOD_fastq/"

def site_edit(row):
    if 'HOT' in row['Cruise_ID']:
        return 'HOT'
    if 'TARA' in row['Cruise_ID']:
        return 'TARA'
    if 'MH_' in row['Cruise_ID']:
        return 'MH'
    if 'XB' in row['Cruise_ID']:
        return 'XB'
    if 'E87' in row['Cruise_ID']:
        return 'E87'
    if len(row['Cruise_ID']) == 1:
        return 'No.'
    else:
        return row['Cruise_ID']

def main():
    samples = pd.read_table(FILE_LIST)['sample'].values.tolist()

    sample_dict = {}
    for fpath in Path(FILE_PREFIX).glob('*'):
        fname = fpath.name.replace('.gz', '').replace('.fastq', '')
        sname = fname[0:-2]  # e.g. "ERR10125018" from file path 
        read_type = fname[-1]  # e.g. "1" or "2" from file path 

        # skip samples not in given list 
        if sname not in samples:
            continue 

        if sname not in sample_dict:
            sample_dict[sname] = {} 
            sample_dict[sname][read_type] = str(fpath) 
        else:
            sample_dict[sname][read_type] = str(fpath) 

    df = pd.DataFrame.from_dict(sample_dict, orient="index").reset_index()

    df = df.rename(columns={
        "index": "sample", '1': 'forward read', '2': 'reverse read'
    })

    df = df.dropna()

    # import metadata and map 
    metadata_df = pd.read_table('sample_metadata.tsv')
    df = pd.merge(df, metadata_df, on=['sample'], how='inner')

    # euphotic or meso
    df['depth_group'] = np.where(df['depth_m'] > 200, 'mesopelagic', 'euphotic')

    # bin depths 
    df['integrated_depth'] = pd.cut(
        df['depth_m'], 
        bins=[0,24,99,150,200,499,1000,2500,4000,6000], 
        labels=['0-24','25-99','100-150','151-200','201-499','500-1000','1001-2500','2501-4000','4001-6000'], 
        right=True 
    )

    df['site'] = df.apply(site_edit, axis=1)

    df.to_csv('../samples.tsv', sep='\t', index=False)

if __name__ == "__main__":
    main()