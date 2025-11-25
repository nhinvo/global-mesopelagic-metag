"""
Purpose: to obtain average abundance for the sample (normalized by SCCG abundance). 

Output: file with 3 columns: [sample_name, clade, average_normalized_abundance]. 
"""
import pandas as pd 
from pathlib import Path 

DIAMOND_FPATH = snakemake.input['diamond_out']  # path to diamond blast output
CLASSIFICATION_FPATH = snakemake.input['kaiju_name_pro']  # path to diamond blast output

ALL_CYCOG_FPATH = snakemake.input['all_cycog_file']  # path to all cycog len
SCCG_FPATH = snakemake.input['sccg_file']  # path to 424 SCCG len

COVERAGE_OUTPUT_FPATH = snakemake.output['coverage_output']  
PREPROCESSED_OUTPUT_FPATH = snakemake.output['parsed_blast']

# # test paths 
# DIAMOND_FPATH = "/orcd/data/chisholm/002/hstor001/bioinfo/projects/24_metaG_deep_analysis/pca-smk/scratch/SCCG_coverage/diamond_blast/SRR9178436.tsv"
# CLASSIFICATION_FPATH = "SRR9178436_names.out"
# ALL_CYCOG_FPATH = "/orcd/data/chisholm/002/hstor001/bioinfo/projects/24_metaG_deep_analysis/pca-smk/inputs/all_cycog_mean_length.txt"
# SCCG_FPATH = "/orcd/data/chisholm/002/hstor001/bioinfo/projects/24_metaG_deep_analysis/pca-smk/inputs/cycog_len.tsv"
# OUTPUT_FPATH = "trash.tsv"


def import_classification():
    """
    Returns a df of clade classification for each read. Cols:
        - 'read_name': fastq read name 
        - 'clade': clade classification (e.g. "HLII-HLVI")
    """
    df = pd.read_table(CLASSIFICATION_FPATH, names=['read_name', 'classification']) 
    print(f'Imported raw Pro kaiju name output:\n{df}\n')

    # split column containing full classification 
    df['classification'] = df['classification'].str.split(';')  

    # get clade (e.g. "HLII-HLVI")
    df['clade'] = df['classification'].str.get(10)\
        .str.replace('Prochlorococcus subclade ', '')  

    # strip and fill NAs with "unclassified"
    df = df.map(lambda x: x.strip() if isinstance(x, str) else x)
    df = df.fillna(value={'clade': 'unclassified'})
    df['clade'] = df['clade'].replace('', 'unclassified')

    df = df[['read_name', 'clade']]
    print(f'Parsed Pro kaiju name output:\n{df}\n')

    return df


def import_diamond_output():
    """
    Returns df of alignment length of all reads with cols: 
        - 'cycog_iid': ID of cycog read mapped to 
        - 'alignment_length': length of read aligned 
    """
    # obtain headers for df (string from blast_reads rule)
    cols = [elem for elem in "qseqid sseqid pident nident length qstart qend sstart send evalue bitscore".split(" ")]
    df = pd.read_table(
        DIAMOND_FPATH, 
        header = None, 
        names = cols, 
    )[['qseqid', 'sseqid', 'length']]
    print(f'Imported raw BLAST output:\n{df}\n')

    # rename cols
    df = df.rename(columns={
        "qseqid": "read_name", 
        "sseqid": "cycog_name", 
        "length": "alignment_length", 
    })

    # obtain cycog id from diamond blast sseqid (cycog_name)
    df['cycog_iid'] = df['cycog_name'].str.split('|').str[1]

    df = df[['read_name', 'cycog_iid', 'alignment_length']]
    print(f'Parsed BLAST output:\n{df}\n')

    return df 


def calculate_coverage(df, classification_df, cycog_df, sccg):
    """
    """
    # merge diamond_df with classification_df
    df = pd.merge(df, classification_df, on=['read_name'], how='left')
    preprocessed_df = df.copy() 

    # make a copy for all Pro reads and combine that to df 
    all_pro = df.copy()
    all_pro['clade'] = 'All-Prochlorococcus'
    df = pd.concat([
        df,
        all_pro
    ])

    # groupby clade and perform coverage calculation 
    groups = df.groupby(['clade'])

    data = {
        'clade': [], 
        'SCCG_coverage': [], 
    }

    for index, cov_df in groups:
        print(f'Performing coverage analysis on: {index[0]}...')
        
        # obtain sum alignment length for each cycog 
        cov_df = cov_df.groupby(['cycog_iid'])['alignment_length'].sum().reset_index()

        # merge then divide by mean length of cycog to obtain estimated count 
        cov_df = pd.merge(cov_df, cycog_df, on=['cycog_iid'], how='inner')
        cov_df['estimated_gene_count'] = cov_df['alignment_length'] / cov_df['mean_length']
        print(f'Coverage normalized by mean length df:\n{cov_df}')

        # obtain mean SCCG coverage 
        sccg_df = cov_df[cov_df['cycog_iid'].isin(sccg)].copy()
        average_SCCG_count = sccg_df['estimated_gene_count'].mean()
        print(f'Mean SCCG coverage df:\n{sccg_df}')
        print(f'Average SCCG coverage: {average_SCCG_count}')

        # save data to dict 
        data['clade'].append(index[0])
        data['SCCG_coverage'].append(average_SCCG_count)

    # create df for coverage data for each clade 
    df = pd.DataFrame(data)

    return preprocessed_df, df


def calculate_coverage_old(df, classification_df, cycog_df, sccg):
    """
    Note: this is the OLD version of coverage calculation, where
    coverage is average of normalized cycogs (without SCCG). 

    Returns 2 df: 
        1. preprocessed_df: df of each read, their blast result, and classification 
        2. df: coverage for each clade 

    df: average coverage for each clade and all Pro with cols: 
        - 'clade': Pro clades (e.g. 'AMZ-I', 'HLII-HLVI')
            - 'All-Prochlorococcus' = coverage of all pro reads (all clades combined)
        - 'normalized_coverage': coverage normalized by SCCG coverage 

    Steps: 
        - For each cycog: 
            - Obtain total alignment length mapped 
            - Divide by mean cycog length to obtain estimated number of cycog 
        - Create sccg_df: df of coverage for SCCG 
            - Obtain average SCCG coverage 
        - Normalize estimated cycog by average SCCG 
        - Obtain average normalized coverage across cycog (with SCCG removed)
    """
    print('Performing coverage analysis using SCCG...')

    # merge diamond_df with classification_df
    df = pd.merge(df, classification_df, on=['read_name'], how='left')
    preprocessed_df = df.copy() 

    # make a copy for all Pro reads and combine that to df 
    all_pro = df.copy()
    all_pro['clade'] = 'All-Prochlorococcus'
    df = pd.concat([
        df,
        all_pro
    ])

    # groupby clade and perform coverage calculation 
    groups = df.groupby(['clade'])

    data = {
        'clade': [], 
        'normalized_coverage': [], 
    }

    for index, cov_df in groups:
        print(f'Performing coverage analysis on: {index[0]}...')
        
        # obtain sum alignment length for each cycog 
        cov_df = cov_df.groupby(['cycog_iid'])['alignment_length'].sum().reset_index()
        print(f'Unprocessed coverage df: {cov_df}')

        # merge then divide by mean length of cycog to obtain estimated count 
        cov_df = pd.merge(cov_df, cycog_df, on=['cycog_iid'], how='inner')
        cov_df['estimated_gene_count'] = cov_df['alignment_length'] / cov_df['mean_length']
        print(f'Mean Cycog normalized coverage df:\n{cov_df}')

        # obtain mean SCCG coverage 
        sccg_df = cov_df[cov_df['cycog_iid'].isin(sccg)].copy()
        average_SCCG_count = sccg_df['estimated_gene_count'].mean()
        print(f'Mean SCCG coverage df:\n{sccg_df}')
        print(f'Average SCCG coverage: {average_SCCG_count}')

        # normalize cycog coverage by mean SCCG coverage
        cov_df['normalized_gene_coverage'] = cov_df['estimated_gene_count'] / average_SCCG_count

        # remove sccg from coverage_df 
        cov_df = cov_df[~cov_df['cycog_iid'].isin(sccg)]

        # average coverage for cycog (gene)
        avg_cov = cov_df['normalized_gene_coverage'].mean()

        # save data to dict 
        data['clade'].append(index[0])
        data['normalized_coverage'].append(avg_cov)

    # create df for coverage data for each clade 
    df = pd.DataFrame(data)

    return preprocessed_df, df


def save_data(preprocessed_df, coverage_df):
    """
    Add sample name and save data as tab delim file. 
    """
    # obtain sample name 
    sname = Path(DIAMOND_FPATH).stem 

    # save preprocessed_df: 
    preprocessed_df['sample'] = sname
    preprocessed_df.to_csv(PREPROCESSED_OUTPUT_FPATH, sep='\t', index=False)

    # save coverage_df
    coverage_df['sample'] = sname
    coverage_df.to_csv(COVERAGE_OUTPUT_FPATH, sep='\t', index=False)

    print(f'Completed coverage estimation for {sname}!')

    return True  


def main():
    # import mean length for all cycogs
    cycog_df = pd.read_table(ALL_CYCOG_FPATH,header=None, names=['cycog_iid','mean_length'])
    print(f'Imported all CYCOG mean length:\n{cycog_df}\n')

    # import list of 424 SCCGs
    sccg_df = pd.read_table(SCCG_FPATH,header=None, names=['cycog_iid','mean_length'])
    sccg = sccg_df['cycog_iid'].values.tolist()
    print(f'Imported all SCCG mean length:\n{sccg_df}\n')

    # import classification of each read
    classification_df = import_classification()

    # import and parse diamond output file 
    diamond_df = import_diamond_output()    

    # obtain average coverage for sample 
    preprocessed_df, coverage_df = calculate_coverage(diamond_df, classification_df, cycog_df, sccg)

    # save data 
    save_data(preprocessed_df, coverage_df)


main()