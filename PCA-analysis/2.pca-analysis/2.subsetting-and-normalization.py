"""
Purpose: normalize cycog abundance for PCA analysis. 
    - Output: a .tsv file with cols: [cycog_iid, normalized_gene_coverage, clade, sname]

Notes: 
    - Run script on cluster using: 
        - sbatch --partition=sched_mit_tami --ntasks=1 --cpus-per-task=2 --mem=50G --time=1-0 --wrap="python3 2.subsetting-and-normalization.py" --job-name=pro-cov
"""
import os
import pandas as pd 
from pathlib import Path 
from datetime import datetime

### INPUT PATHS ### 
CLASSIFICATION_DIR = "../../coverage-smk/scratch/classification/kaiju_name_pro"
DIAMOND_DIR = "../../coverage-smk/scratch/coverage_analysis/diamond_blast"
RANDOM_STATE = [31,44,56,77,99,104,134,141,156,187]
ALL_CYCOG_DF = pd.read_table("../../coverage-smk/inputs/all_cycog_length.tsv", header=None, names=['cycog_iid','mean_length'])
SCCG_DF = pd.read_table("../../coverage-smk/inputs/sccg_len.tsv", header=None, names=['cycog_iid','mean_length'])

def process_classification(fpath):
    """
    Returns df with cols: [clade, row_count]

    Import and parse kaiju name output for pro reads
        - Note: similar to the import_classification() function
        in 3a.coverage_analysis.py script  but with sum() for each clade
    """
    df = pd.read_table(
        fpath, 
        names=['read_name', 'classification'],
        dtype={'read_name': str, 'classification': str}
    ) 

    # split column containing full classification 
    df['classification'] = df['classification'].str.split(';')  

    # get clade (e.g. "HLII-HLVI")
    df['clade'] = df['classification'].str.get(10)\
        .str.replace('Prochlorococcus subclade ', '')  

    # strip and fill NAs with "unclassified"
    df = df.applymap(lambda x: x.strip() if isinstance(x, str) else x)
    df = df.fillna(value={'clade': 'unclassified'})
    df['clade'] = df['clade'].replace('', 'unclassified')

    df = df[['read_name', 'clade']]

    return df


def import_read_count(classification_dir, cov_df):
    """
    Returns df with cols: [clade, min]
    - lowest read count for each clade 
    """
    out_fpath = 'data/read_count.tsv'

    # import file if already exists 
    if os.path.exists(out_fpath):
        print(f'{datetime.now()}: {out_fpath} file already exists, importing file instead...')
        df = pd.read_table(out_fpath)

        df = df.groupby('clade')['read_count'].agg(['min']).reset_index()

        return df

    print(f'{datetime.now()}: Performing import_read_count()...')

    # obtain list of samples that passed coverage filtering
    samples = cov_df['sample'].values.tolist()
    
    # input sample paths 
    fpaths = [
        fpath for fpath in Path(classification_dir).glob('*')
        if Path(fpath).stem.replace('_names', '') in samples
    ]

    # list of output df for each sample 
    dfs = []

    for i, fpath in enumerate(fpaths):
        print(f'{datetime.now()}: {i}/{len(fpaths)}...')
        sname = Path(fpath).stem.replace('_names','')

        # import and prep classification df - returns: [name, clade]
        df = process_classification(fpath)

        # for each clade, count number of reads 
        df = df.groupby('clade').size().reset_index(name='read_count')

        # add sample name 
        df['sample'] = sname 

        dfs.append(df)

    df = pd.concat(dfs)
    df = pd.merge(df, cov_df, on=['sample', 'clade'], how='inner')
    print(f'{datetime.now()}: Processed read count data:\n{df}\n')

    # save df and obtain lowest read count 
    df.to_csv(out_fpath, sep='\t', index=False)

    df = df.groupby('clade')['read_count'].agg(['min']).reset_index()

    return df


def import_diamond_output(blast_fpath):
    """
    Returns df of alignment length of all reads with cols: 
        - 'cycog_iid': ID of cycog read mapped to 
        - 'alignment_length': length of read aligned 
    """
    # obtain headers for df (string from blast_reads rule)
    cols = [elem for elem in "qseqid sseqid pident nident length qstart qend sstart send evalue bitscore".split(" ")]
    df = pd.read_table(
        blast_fpath, 
        header = None, 
        names = cols, 
    )

    # rename cols
    df = df.rename(columns={
        "qseqid": "read_name", 
        "sseqid": "cycog_name", 
        "length": "alignment_length", 
    })

    # obtain cycog id from diamond blast sseqid (cycog_name)
    df['cycog_iid'] = df['cycog_name'].str.split('|').str[1]

    # sort and remove duplicate to obtain best match 
    df = df.sort_values(by=['pident'], ascending=[False])
    df = df.drop_duplicates(subset='read_name', keep='first')  # keep hit with highest pident

    # filter for cols 
    df = df[['read_name', 'cycog_iid', 'alignment_length']]

    return df 


def normalize_blast(df):
    """
    Returns df with cols: ['cycog_iid', 'normalized_gene_coverage']
        - Normalizes cycog abundance using SCCG average coverage. 
    """
    # obtain sum alignment length for each cycog 
    df = df.groupby(['cycog_iid'])['alignment_length'].sum().reset_index()

    # merge then divide by mean length of cycog to obtain estimated count 
    df = pd.merge(df, ALL_CYCOG_DF, on=['cycog_iid'], how='inner')
    df['estimated_gene_count'] = df['alignment_length'] / df['mean_length']

    # obtain mean SCCG coverage 
    sccg_df = pd.merge(df, SCCG_DF, on=['cycog_iid'], how='inner')
    average_SCCG_count = sccg_df['estimated_gene_count'].mean()

    # normalize cycogs by SCCG coverage 
    df['normalized_gene_coverage'] = df['estimated_gene_count'] / average_SCCG_count

    # remove sccg from df
    df = df[~df['cycog_iid'].isin(SCCG_DF['cycog_iid'].values.tolist())]

    df = df[['cycog_iid', 'normalized_gene_coverage']]

    return df 


def pca_prep_clade(df, read_names, min_read_count):
    """
    Returns df with cols: ["cycog_iid", "normalized_gene_coverage"]
        - normalized_gene_coverage: mean across 10 subsets 
    """
    # filter to obtain reads classified as clade provided 
    df = df[df['read_name'].isin(read_names)].copy()

    # perform subsetting 10 times and obtain normalized cycog abundance 
    dfs = [] 
    for state in RANDOM_STATE:
        # randomly sample n rows from df 
        subset_df = df.sample(
            n=min(int(min_read_count), len(df)), 
            random_state=int(state)
        )

        normalized_df = normalize_blast(subset_df)
        dfs.append(normalized_df)

    # combine normalized coverage for all subsets 
    df = pd.concat(dfs)

    # obtain mean across subsets 
    df = df.groupby(['cycog_iid'])['normalized_gene_coverage'].mean().reset_index()

    return df 


def pca_prep_sample(blast_fpath, classification_fpath, clades, read_count_df, sname):
    """
    Returns df with cols: ["clade", "cycog_iid", "normalized_gene_coverage"]
        - for each clade: subset 10 times and obtain mean normalized_gene_coverage
        across 10 random subsets. 
    """
    out_fpath = f'data/normalized_coverage_sample/{sname}.tsv'

    # import file if already exists 
    if os.path.exists(out_fpath):
        print(f'{datetime.now()}: {out_fpath} file already exists, importing file instead...')
        df = pd.read_table(out_fpath)

        return df

    # else, run script to process:
    # import & reformat blast results
    blast_df = import_diamond_output(blast_fpath)

    # import & reformat pro read classification 
    class_df = process_classification(classification_fpath)

    # for each clade, perform pca analysis 
    dfs = []  # list to store normalized df output 
    for clade in clades:
        # filter classification df to obtain read name 
        read_names = class_df[class_df['clade'] == clade]['read_name'].values.tolist()

        # obtain lowest read count for clade 
        lowest_count = read_count_df.loc[read_count_df['clade'] == clade, 'min']

        # perform pca prep for clade (obtain normalized_gene_coverage across 10 subsets)
        normalized_df = pca_prep_clade(blast_df, read_names, lowest_count)
        normalized_df['clade'] = clade

        dfs.append(normalized_df)

    df = pd.concat(dfs)

    df.to_csv(out_fpath, sep='\t', index=False)
    print(f'Finished processing {sname}')

    return df 


def pca_prep(diamond_dir, classification_dir, read_count_df, cov_df):
    """
    """
    # output path for final df 
    out_fpath = 'data/normalized_coverage_pca.tsv'

    # output dir for normalized clade df
    Path('data/normalized_coverage_sample').mkdir(exist_ok=True, parents=True)

    print(f'{datetime.now()}: Performing pca_prep()...')
    
    # list of samples that passed
    samples = cov_df['sample'].values.tolist()

    # input list of diamond fpaths to process - 341 samples 
    fpaths = [
        fpath for fpath in Path(diamond_dir).glob('*')
        if Path(fpath).stem in samples
    ]

    # sectioning
    # fpaths = fpaths[0:68]
    # fpaths = fpaths[68:136]
    # fpaths = fpaths[137:205]
    # fpaths = fpaths[205:273]
    # fpaths = fpaths[273:]

    dfs = [] 
    for i, fpath in enumerate(fpaths):
        print(f'{datetime.now()}: {i}/{len(fpaths)}...')

        sname = Path(fpath).stem 

        # obtain path to read classification for sample 
        classification_fpath = f'{classification_dir}/{sname}_names.out'

        # obtain clade in sample that passed 
        clades = cov_df.loc[cov_df['sample'] == sname, 'clade'].tolist()

        # process blast output 
        df = pca_prep_sample(fpath, classification_fpath, clades, read_count_df, sname)
        df['sname'] = sname

        dfs.append(df)

    df = pd.concat(dfs)
    df.to_csv(out_fpath, sep='\t', index=False)

    return False 

def main():
    # import samples that passed coverage 
    cov_df = pd.read_table('data/normalized_coverage_filtered.tsv')[['sample', 'clade']]

    # obtain table of lowest read count per clade
    read_count_df = import_read_count(CLASSIFICATION_DIR, cov_df)

    # prepare data for pca 
    df = pca_prep(DIAMOND_DIR, CLASSIFICATION_DIR, read_count_df, cov_df)


main()