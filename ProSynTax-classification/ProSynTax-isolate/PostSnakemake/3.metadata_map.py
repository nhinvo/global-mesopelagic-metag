import pandas as pd 
from pathlib import Path 

OUTDIR = 'data/final_data'

def process_summary_data():
    """
    Merge summary data with sample metadata and edit 
    to follow preferred format. 
    """
    # LOD filtered summary df 
    df = pd.read_table('data/LOD_filtering/summary_read_count.tsv')
    df = df.rename(columns={'sample_name': 'sample', 'cruise_ID': 'Cruise ID'})

    temp_df = pd.read_excel('data/updated_deep_metaG_metadata_v6.xlsx')
    temp_df = temp_df[['sample', 'integrated_depth', 'Cruise_ID']]

    df = pd.merge(df, temp_df, on=['sample'], how='inner')

    df = df[df['summary_type'] == 'reads'].copy()

    df['pico_count'] = df['Prochlorococcus'] + df['Synechococcus']
    df['total_count'] = df['Prochlorococcus'] + df['Synechococcus'] + df['other_genus'] + df['unclassified']
    df['classified_count'] = df['Prochlorococcus'] + df['Synechococcus'] + df['other_genus']
    
    df['percent_abundance'] = (df['pico_count'] / df['total_count']) * 100
    df['pro_abundance'] = (df['Prochlorococcus'] / df['total_count']) * 100
    df['pro_syn_ratio'] = df['Prochlorococcus'] / df['Synechococcus']
    df['pro_classified_abundance'] = (df['Prochlorococcus'] / df['classified_count']) * 100 
    
    # samples df 
    sdf = pd.read_csv('data/updated_deep_metaG_metadata.csv')
    sdf = sdf.drop_duplicates(subset=['sample'])
    sdf = sdf.drop('integrated_depth', axis=1)

    # merge the 2 datasets 
    df = pd.merge(df, sdf, on=['sample'], how='inner')

    # rename cols to match with desired names
    df = df.rename(columns={
        'Prochlorococcus': 'pro_count',
        'Synechococcus': 'syn_count',
    })

    # reorder column to what Allison prefers 
    col_order = [
        'sample_name',
        'UNOL ID',
        'Cruise_ID',
        'sample',
        'latitude',
        'longitude',
        'depth_m',
        'integrated_depth',
        'lower_filter_size (μm)',
        'upper_filter_size (μm)',
        'paper',
        'dataset',
        'time_of_day',
        'sampling month',
        'sampling year',
        'total_count',
        'classified_count',
        'pico_count', 
        'percent_abundance',
        'pro_abundance',
        'pro_syn_ratio',
        'pro_classified_abundance',
    ]

    df = df[col_order]

    df.to_csv(f'{OUTDIR}/summary_read_count.tsv', sep='\t', index=False)
    df.to_excel(f'{OUTDIR}/updated_deep_metaG_metadata_v7.xlsx', index=False)

def main():
    Path(OUTDIR).mkdir(exist_ok=True)

    # summary data 
    process_summary_data()


if __name__ == "__main__":
    main()