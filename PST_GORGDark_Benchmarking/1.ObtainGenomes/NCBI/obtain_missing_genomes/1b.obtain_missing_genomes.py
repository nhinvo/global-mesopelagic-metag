"""
Purpose: to find genomes in GORG-AMZ that are missing in the current 
genome set 
"""
import pandas as pd 

if __name__ == "__main__": 
    full_path = "../data/1.download_prep/ProSynTaxid20231205_GorgCycogAmz.xlsx"  # all the genomes (full) 
    current_path = "../data/database_metadata/genome2ecotype.tsv"  # what we have currently (current)

    full = pd.read_excel(full_path, sheet_name='Pro_syn_virus_key')
    full = full[~(full['Group'] == 'Virus')]
    full['Ecotype'] = full['Ecotype'].astype(str)
    full = full[~full['Ecotype'].str.contains('AMZ')]
    # genomes = full['Genome'].values.tolist()

    current = pd.read_table(current_path)
    current_genomes = current['genome'].values.tolist()

    # find current genomes that are missing
    missing = full[~full['Genome'].isin(current_genomes)]
    missing.to_csv('missing_genomes.tsv', sep='\t', index=False)