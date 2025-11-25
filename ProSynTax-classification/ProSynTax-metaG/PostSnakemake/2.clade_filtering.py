"""
Parse normalized data. Group clade below threshold into "unclassified".
"""
import pandas as pd 
from pathlib import Path 

NORMALIZED_COUNTS = "../results/normalized_counts.tsv"
REALTIVE_GE_THRESHOLD = 10  # min 10% abundance 
OUTDIR = 'data/final_data'

def main():
    Path(OUTDIR).mkdir(exist_ok=True)

    df = pd.read_table(NORMALIZED_COUNTS)
    df = df[df['genus'] == 'Prochlorococcus'].copy()

    # group by samples 
    groups = df.groupby(['sample_name'])

    dfs = [] 
    for index, df in groups:
        total = df['genome_equivalents'].sum()
        df['relative_genome_equivalents'] = (df['genome_equivalents'] / total) * 100 

        # rows that passed the threshold - keep 
        passed = df[
            (df['relative_genome_equivalents'] >= REALTIVE_GE_THRESHOLD)
            & (df['clade'] != 'unclassified')
        ] 

        # rows that don't pass threshold - group into "unclassified"
        failed = df[
            (df['relative_genome_equivalents'] < REALTIVE_GE_THRESHOLD)
            | (df['clade'] == 'unclassified')
        ] 

        if len(failed) > 1:      
            new_row = pd.DataFrame({
                'sample_name': [failed.iloc[0,0]],
                'genus': [failed.iloc[0,1]],
                'clade': ['unclassified'], 
                'alignment_length': [failed['alignment_length'].sum()], 
                'genome_equivalents': [failed['genome_equivalents'].sum()], 
                'relative_genome_equivalents': [failed['relative_genome_equivalents'].sum()], 
            })
        else:
            new_row = pd.DataFrame()

        df = pd.concat([passed, new_row])
        dfs.append(df)

    df = pd.concat(dfs)
    df.to_csv(f'{OUTDIR}/normalized_counts.tsv', sep='\t', index=False)

main()