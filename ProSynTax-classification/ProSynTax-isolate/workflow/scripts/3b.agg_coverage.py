"""
Purpose: to filter coverage: 
    - Minimum coverage based on COVERAGE_THRESHOLD
    - Each site (Cruise_ID col) must have at least 1 meso
    and 1 euphotic sample 
"""
import pandas as pd 
from pathlib import Path 


COVERAGE_FPATHS = snakemake.input['parsed_coverage_outputs']  # path to parsed coverage output 

COV_OUTPUT = snakemake.output['normalized_coverage']  


def import_coverage():
    """
    """
    df = pd.concat([
        pd.read_table(fpath) for fpath in COVERAGE_FPATHS
    ])

    # re-order columns
    df = df[['sample', 'clade', 'SCCG_coverage']]  

    # save data 
    df.to_csv(COV_OUTPUT, sep='\t', index=False)


def main():
    # import all coverage dfs
    import_coverage()


main()