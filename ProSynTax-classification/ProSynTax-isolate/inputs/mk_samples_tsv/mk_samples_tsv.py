import os 
import pandas as pd 
from pathlib import Path 

RAW_READ_DIR = [
    '/orcd/data/chisholm/002/hstor001/chisholmlab/experiment_repository/2024', 
    '/orcd/data/chisholm/002/eofe-data008/chisholmlab/experiment_repository/2023', 
]

def obtain_fastq():
    """
    Obtain all fastq paths in RAW_READ_DIR paths. 
    """
    # out_fpath = 'fastq_paths.txt'

    # # import file if already exists 
    # if os.path.exists(out_fpath):
    #     print(f'{datetime.now()}: {out_fpath} file already exists, importing file instead...')
    #     df = pd.read_table(out_fpath)

    #     lowest_count = df['read_count'].min()

    #     return df

    fastq_fpaths = []

    for dir_path in RAW_READ_DIR:
        for fpath in Path(dir_path).glob('*/*/*.fastq'):
            fastq_fpaths.append(fpath)

    return fastq_fpaths

def main():
    all_fastq = obtain_fastq()

    df = pd.read_table(
        'metaG_enrichment_table.tsv', 
        usecols=['*sample_name', 'BMC ID', 'BMC Sequencing Run']
    )

    # drop empty rows 
    df = df.dropna()

    # strip strings in all cols 
    df[df.columns] = df.apply(lambda x: x.str.strip())

    # rename cols 
    df = df.rename(columns={
        '*sample_name': 'sample',
    })

    new_rows = [] 
    for index, row in df.iterrows():
        # obtain sample fname and parent dir name 
        fname_prefix = row['BMC ID']
        parent_dir_name = row['BMC Sequencing Run']

        # obtain forward and reverse paths for sample 
        fpaths = [str(fpath) for fpath in all_fastq if fname_prefix in str(fpath) and parent_dir_name in str(fpath)]

        forward_path = [fpath for fpath in fpaths if '_1_sequence' in fpath][0]
        reverse_path = [fpath for fpath in fpaths if '_2_sequence' in fpath][0]

        row['forward read'] = forward_path
        row['reverse read'] = reverse_path

        new_rows.append(row)

    df = pd.DataFrame(new_rows)
    df.to_csv('../samples.tsv', sep='\t', index=False)

main()