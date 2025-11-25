"""
Purpose: to filter coverage: 
    - Minimum coverage based on COVERAGE_THRESHOLD
    - Each site (Cruise_ID col) must have at least 1 meso
    and 1 euphotic sample 
"""
import pandas as pd 
from pathlib import Path 


COVERAGE_FPATHS = snakemake.input['parsed_coverage_outputs']  # path to parsed coverage output 
SAMPLES_TSV = snakemake.input['samples_tsv']  
COVERAGE_THRESHOLD = snakemake.params['coverage_threshold']  

COV_OUTPUT = snakemake.output['normalized_coverage']  
FILTERED_COV_OUTPUT = snakemake.output['normalized_coverage_filtered']  
FAILED_SITE_OUTPUT = snakemake.output['failed_sites']  


def import_coverage(samples_df):
    """
    """
    df = pd.concat([
        pd.read_table(fpath) for fpath in COVERAGE_FPATHS
    ])

    # combine with samples df 
    df = pd.merge(df, samples_df, on=['sample'], how='inner')

    # re-order columns
    # df = df[['sample', 'Cruise_ID', 'clade', 'depth_group', 'normalized_coverage']]  # old version - cycog coverage normalized by SCCG 
    df = df[['sample', 'Cruise_ID', 'clade', 'depth_group', 'SCCG_coverage']]  # new version - average SCCG coverage 

    # create copy of unfiltered version 
    unfiltered_df = df.copy()

    # filter to obtain rows that passed threshold 
    # df = df[df['normalized_coverage'] > COVERAGE_THRESHOLD]  # old version 
    df = df[df['SCCG_coverage'] > COVERAGE_THRESHOLD]

    # perform site filtering
    site_groups = df.groupby(['Cruise_ID', 'clade'])
    passed = []  # list for groups that passed 
    failed = [] # list for groups that failed 

    for index, sdf in site_groups:
        mesopelagic_count = len(sdf[sdf['depth_group'] == 'mesopelagic'])
        euphotic_count = len(sdf[sdf['depth_group'] == 'euphotic'])

        if (mesopelagic_count >= 1) and (euphotic_count >= 1):
            passed.append(sdf)

        else:
            print(f'Site "{index[0]}" Clade "{index[1]}" does not pass conditions.')
            failed.append(sdf)

    # concat groups that passed 
    try: 
        filtered_df = pd.concat(passed)
    except:
        filtered_df = pd.DataFrame(columns=df.columns)

    # concat groups that failed 
    try:
        failed_df = pd.concat(failed)
    except:
        failed_df = pd.DataFrame(columns=df.columns)

    return unfiltered_df, filtered_df, failed_df


def save_data(unfiltered_df, filtered_df, failed_df):
    """
    Save all dfs 
    """
    unfiltered_df.to_csv(COV_OUTPUT, sep='\t', index=False)

    filtered_df.to_csv(FILTERED_COV_OUTPUT, sep='\t', index=False)

    failed_df.to_csv(FAILED_SITE_OUTPUT, sep='\t', index=False)

    return True 


def main():
    # import samples metadata (depth, site)
    samples_df = pd.read_table(SAMPLES_TSV)[['sample', 'Cruise_ID', 'depth_group']]

    # import all coverage dfs
    unfiltered_df, filtered_df, failed_df = import_coverage(samples_df)

    save_data(unfiltered_df, filtered_df, failed_df)


main()