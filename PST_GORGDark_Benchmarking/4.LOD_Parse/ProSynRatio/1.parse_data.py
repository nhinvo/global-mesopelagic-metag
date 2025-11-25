import os
import pandas as pd 
from pathlib import Path 


def process_kaiju_name(dir_path):
    """
    Return miclassified df. 
    Import all kaiju_name outputs from snakemake pipeline. 
    """
    false_pos_data = {
        'sample_name': [], 
        'classified_Prochlorococcus': [], 
        'classified_Synechococcus': [], 
        'false_pos_Prochlorococcus': [], 
    }

    for fpath in Path(dir_path).glob('*names.out'):
        # obtain data from file path 
        fname = fpath.stem  # e.g. subset_8_99.9_Syn_0.1_Pro_names
        sample_name = fname.replace('_names', '')  # e.g. subset_8_99.9_Syn_0.1_Pro

        df = pd.read_table(fpath, names=['status', 'read_name', 'taxon_id', 'full_taxon'])[['read_name', 'full_taxon']]

        false_pos_data['sample_name'].append(sample_name)

        # count reads/rows classified as Pro 
        false_pos_data['classified_Prochlorococcus'].append(
            len(df[df['full_taxon'].str.contains('Prochlorococcus', na=False)])
        )

        # count reads/rows classified as Syn
        false_pos_data['classified_Synechococcus'].append(
            len(df[df['full_taxon'].str.contains('Synechococcus', na=False)])
        )

        # count Syn reads classified as Pro 
        false_pos_data['false_pos_Prochlorococcus'].append(
            len(df[
                (df['full_taxon'].str.contains('Prochlorococcus', na=False))
                & (df['read_name'].str.contains('Synechococcus'))
            ])
        )

    df = pd.DataFrame(false_pos_data)

    # metadata 
    df['subset_num'] = df['sample_name'].str.split('_').str[1]
    df['subset_num'] = df['subset_num'].astype(int)
    df['group'] = df['sample_name'].apply(lambda x: "_".join(x.split("_")[2:]))

    return df

def import_names_data(dir_path):
    """
    """
    out_fpath = "data/kaiju_names_data.tsv"

    # check if the output file already exists
    if os.path.exists(out_fpath):
        print(f"The file '{out_fpath}' already exists. Importing already-made table...")

        df = pd.read_table(out_fpath)
        return df

    else:
        print(f"The file '{out_fpath}' does not exist. Running code...")

        df = process_kaiju_name(dir_path)
        df.to_csv(out_fpath, sep='\t', index=False)
        return df

def main():
    Path('data').mkdir(exist_ok=True)  # make output dir 

    # obtain counts of false positive Pro 
    scratch_dir = "../../3.LOD_Benchmark/4-ProSynRatio/3.Classifier/scratch/classified_kaiju_read_output/"
    df = import_names_data(scratch_dir)

    df['ProSynRatio'] = df['classified_Prochlorococcus'] / df['classified_Synechococcus']
    df['misclassified_Pro_rate'] = df['false_pos_Prochlorococcus'] / df['classified_Prochlorococcus']

    df.to_csv('data/parsed_data.tsv', sep='\t', index=False)

    # remove samples that failed
    # failed_samples = ['subset_9_75_Syn_25_Pro']
    # df = df[~df['sample_name'].isin(failed_samples)]

    # obtain mean and std 
    cols_to_agg = ['ProSynRatio', 'misclassified_Pro_rate']
    df = df.groupby('group')[cols_to_agg].agg(['mean', 'std']).reset_index()

    df.columns = [
        f"{col[0]}_{col[1]}" if col[1] else col[0] 
        for col in df.columns
    ]

    df.to_csv('data/summary_parsed_data.tsv', sep='\t', index=False)



main()