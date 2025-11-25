"""
Purpose: to filter samples by coverage (5X)
"""
import pandas as pd
from pathlib import Path 

SAMPLE_COVERAGE = "../../coverage-smk/results/normalized_coverage.tsv"

def import_cov_data(fpath):
    """
    """
    df = pd.read_table(fpath)

    df = df[
        (df['SCCG_coverage'] >= 5)
        & (df['clade'] != 'All-Prochlorococcus')
        & (df['clade'] != 'unclassified')
    ].copy()

    return df


def main():
    Path('data').mkdir(exist_ok=True)

    # import coverage data 
    df = import_cov_data(SAMPLE_COVERAGE)

    # save coverage df 
    df.to_csv('data/normalized_coverage_filtered.tsv', sep='\t', index=False)

main()