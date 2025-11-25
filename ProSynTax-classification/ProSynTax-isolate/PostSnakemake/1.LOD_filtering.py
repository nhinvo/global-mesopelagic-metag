import pandas as pd 
import numpy as np
from pathlib import Path 

# LOD filtering params 
# 5% 
PROSYN_RATIO = 0.51  # 5% 
PRO_ABUNDANCE = 0.00098  # 5% --> 0.098% min pro abundance  
MINIMUM_CLASSIFIED_COUNT = 500000

# 10% 
# PROSYN_RATIO = 0.27  # 5% 
# PRO_ABUNDANCE = 0.0005  # 5% --> 0.098% min pro abundance  

OUTDIR = 'data/LOD_filtering'


def reformat_df(df):
    """
    Returns a df with cols: [sample_name, summary_type, each value in genus_list]
        - summary_type: 'percent' or 'reads'
    """
    # convert cols ['reads', 'percent'] into row values in new col 'summary_type'
    df = pd.melt(
        df, 
        id_vars = ['taxon_name', 'sample_name'], 
        value_vars = ['reads', 'percent'], 
        var_name = 'summary_type', 
        value_name = 'value'
    )

    # long to wide
    df = df.pivot(index=['sample_name', 'summary_type'], columns='taxon_name', values='value').reset_index()
    df.columns.name = None  # remove index name 

    # sort before saving (to group 'percent'/'reads' rows together)
    df = df.sort_values(by=['summary_type'])

    return df


def import_snakemake_output(dir_path):
    """
    Import summary_read_count and normalized_counts tables for all Snakemake runs. 
    """
    # import normalized df 
    normalized_df = pd.read_table(f'{dir_path}/normalized_counts.tsv')

    # import summary (raw read count) df
    summary_df = pd.read_table(f'{dir_path}/summary_read_count.tsv')
    summary_df = reformat_df(summary_df)  # long to wide 

    return summary_df, normalized_df


def obtain_LOD_summary(df):
    """
    Counts of True/False for all Conditions. 
    """
    cols = df.columns
    cols = [col for col in cols if 'Condition' in col or col=='Sample Pass']
    df = df[cols]

    df = df.apply(pd.value_counts)
    df.to_excel(f'{OUTDIR}/LOD_summary.xlsx')


def perform_LOD(df):
    """
    Returns a list of samples that passed LOD filtering. 
    """
    # filter for read count rows only (remove pcnt rows)
    df = df[df['summary_type'] == 'reads'].copy()  

    ## 1a. Obtain Pro/Syn Ratio ### 
    df['Pro/Syn Ratio'] = df['Prochlorococcus'] / df['Synechococcus']
    df['Pro/Syn Ratio Condition'] = (df['Pro/Syn Ratio'] > PROSYN_RATIO)

    ## 1b. Obtain Pro Abundance ## 
    df['Total Classified Read'] = df['Prochlorococcus'] + df['Synechococcus'] + df['other_genus']
    df['Pro Abundance'] = df['Prochlorococcus'] / df['Total Classified Read']
    df['Pro Abundance Condition'] = df['Pro Abundance'] > PRO_ABUNDANCE

    ## 1c. Classified Count ## 
    df['Classified Count Condition'] = df['Total Classified Read'] >= MINIMUM_CLASSIFIED_COUNT

    ### 2. Final LOD ### 
    df['Sample Pass'] = df[[
        'Pro/Syn Ratio Condition', 
        'Pro Abundance Condition', 
        'Classified Count Condition',
    ]].all(axis=1)  # both cols have to be True for sample to pass (True)

    # obtain LOD summary 
    obtain_LOD_summary(df)

    # save table of whether samples passed/failed
    df.to_csv(f'{OUTDIR}/LOD_table.tsv', sep='\t', index=False)
    df.to_excel(f'{OUTDIR}/LOD_table.xlsx', index=False)

    samples = df[df['Sample Pass'] == True]['sample_name'].tolist()

    return samples 


def LOD_filter(df, LOD_samples, fname):
    """
    Filter to remove samples that did not pass LOD filterting and save df. 
    """
    # filter table for samples that passed LOD
    df = df[df['sample_name'].isin(LOD_samples)]

    # save table
    df.to_csv(f'{OUTDIR}/{fname}.tsv', sep='\t', index=False)


def main():
    Path(OUTDIR).mkdir(exist_ok=True, parents=True)

    # import result tables from Snakemake runs
    summary_df, normalized_df = import_snakemake_output('../results')

    # obtain list of samples that passed LOD filtering 
    LOD_samples = perform_LOD(summary_df)

    # filter snakemake results 
    LOD_filter(summary_df, LOD_samples, 'summary_read_count')
    LOD_filter(normalized_df, LOD_samples, 'normalized_counts')


if __name__ == "__main__":
    main()