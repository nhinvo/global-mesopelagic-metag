"""
Create genome2ecotype file for genomes downloaded. 
"""
import sys 
import pandas as pd 
from pathlib import Path 
from multiprocessing import Pool, cpu_count

NUM_CPU = 10
GENOME_DIR = "../1.ObtainGenomes"
PROSYN_CLASSIFICATION_PST = "data/1.Inputs/ProSynTaxGenomes.csv"
PROSYN_CLASSIFICATION_GORG_DARK = "data/1.Inputs/GORG-Dark_Pro_Syn_Classification.csv"
REFORMATTED_OUTDIR = "data/2.ReformattedGenomes"
LINE_LENGTH = 70

def obtain_het_metadata():
    """
    Returns df of het genomes downloaded with cols: [Genome, Clade, Group]
    """
    # list to store genome names 
    het_genomes = []

    for fpath in Path(GENOME_DIR).glob('*/HeterotrophGenomes/*'):
        genome_name = fpath.stem

        het_genomes.append(genome_name)

    df = pd.DataFrame({
        'Genome': het_genomes, 
    })

    df['Clade'] = 'Heterotroph'
    df['Group'] = 'Heterotroph'

    return df 

def import_prosyn_classification():
    """
    Returns df of ProSyn genomes classification with cols: [Genome, Clade, Group]
    """
    df1 = pd.read_csv(PROSYN_CLASSIFICATION_PST)[['organism', 'genus', 'clade']]
    df1 = df1[df1['genus'].str.contains('Synechococcus|Prochlorococcus', regex=True)]
    
    # clade edit - to match with prosyntax output 
    df1.loc[df1['clade'] == 'HLII', 'clade'] = 'HLII-HLVI'  # HLII to HLII-HLVI
    df1.loc[df1['clade'] == 'HLVI', 'clade'] = 'HLII-HLVI'  # HLVI to HLII-HLVI

    df1.loc[df1['clade'] == 'HLIII', 'clade'] = 'HLIII-HLIV'  # HLIII to HLIII-HLIV
    df1.loc[df1['clade'] == 'HLIV', 'clade'] = 'HLIII-HLIV'  # HLIV to HLIII-HLIV

    df2 = pd.read_csv(PROSYN_CLASSIFICATION_GORG_DARK)[['SAG', 'genus', 'clade']]
    df2 = df2.rename(columns={'SAG': 'organism'})

    df = pd.concat([df1, df2])
    df = df.rename(columns={
        'organism': 'Genome', 
        'genus': 'Group',
        'clade': 'Clade',
    })

    return df 



def obtain_prosyn_metadata():
    """
    Returns df of ProSyn genomes downloaded with cols: [Genome, Clade, Group]
    """
    # import prosyn genome classification 
    cdf = import_prosyn_classification()

    # list to store genome names 
    prosyn_genomes = []

    for fpath in Path(GENOME_DIR).glob('*/ProSynGenomes/*'):
        genome_name = fpath.stem

        prosyn_genomes.append(genome_name)

    df = pd.DataFrame({
        'Genome': prosyn_genomes, 
    })

    # merge to obtain clade/genus data for genomes in prosyntax only 
    df = pd.merge(df, cdf, on=['Genome'], how='inner')

    return df     


def obtain_metadata():
    """
    """
    het_df = obtain_het_metadata()
    prosyn_df = obtain_prosyn_metadata()

    df = pd.concat([prosyn_df, het_df])
    df = df[['Genome', 'Clade', 'Group']]
    df.to_csv('data/genome2ecotype.tsv', sep='\t', index=False)

    return df 

def reformat_fna(fpath):
    """
    Reformat downloaded fna files so that all sequence lines are the same length. 
    (same number of character each line)

    params:
    df: genome2ecotype df created earlier in script 
    GENOME_DIR: input dir of genomes 
    REFORMATTED_OUTDIR: output dir for genomes 
    LINE_LENGTH: how long to make each sequence line 
    """
    genome_name = fpath.stem 

    try: 
        with open(fpath, 'r') as input_file, open(f'{REFORMATTED_OUTDIR}/{genome_name}.fna', 'w') as output_file:
            seq_lines = []
            for line in input_file:
                line = line.strip()
                if not line or line.startswith('>'):
                    # ignore header lines and blank lines
                    continue 
                seq_lines.append(line.strip())
            
            combined_seq = ''.join(seq_lines)
            # split combined lines into lines of specified len
            split_lines = [combined_seq[i:i+LINE_LENGTH] for i in range(0, len(combined_seq), LINE_LENGTH)]

            # write the split lines to the output file
            output_file.write(f'>{genome_name}\n')
            for split_line in split_lines:
                output_file.write(split_line + '\n')

        print(f'Completed reformatting of: {genome_name}!')

    except Exception as e:
        print(f"An error occurred with {genome_name}: {e}", file=sys.stderr)

    return True 


def parallel_reformat_fna(df):
    """
    Parallel reformat fna file. 
    """
    # make output dir 
    Path(REFORMATTED_OUTDIR).mkdir(parents=True, exist_ok=True)

    # list of genomes to reformat 
    genome_names = df['Genome'].values.tolist()

    # list of genome paths 
    hets_genomes = [fpath for fpath in Path(GENOME_DIR).glob('*/HeterotrophGenomes/*')]
    prosyn_genomes = [fpath for fpath in Path(GENOME_DIR).glob('*/ProSynGenomes/*')]
    fpaths = hets_genomes + prosyn_genomes

    # obtain list of fpaths to process (genomes in prosyntax list)
    reformat_fna_inputs = [fpath for fpath in fpaths if fpath.stem in genome_names]

    with Pool(processes=NUM_CPU) as pool:
        pool.map(reformat_fna, reformat_fna_inputs)  

    print('Reformat genome files complete!')

def main():
    # 1. obtain metadata (e.g. genome/ecotype/group)
    df = obtain_metadata()

    # 2. reformat fasta file to fit mason read sim input requirements 
    parallel_reformat_fna(df)

if __name__ == "__main__": 
    main()