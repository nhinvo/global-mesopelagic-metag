import os 
import numpy as np 
import pandas as pd 
from pathlib import Path 

## INPUTS ## 
# PST data (no GORG-DARK)
PST_GENOME_DIR = '/orcd/data/chisholm/002/hstor001/nvo/projects/25_PST_GORGDark_Benchmarking/2.PrepGenomeDB/data/2.ReformattedGenomes'
PST_METADATA = "data/1_AnvioPrep/GenomeMetadata/PST_genome2ecotype.tsv" 
PST_LIST = 'data/1_AnvioPrep/GenomeMetadata/PST_high_quality_pro.tsv' # list of high quality genome to use 
GORGTROPICS_COMPLETENESS = "data/1_AnvioPrep/GenomeMetadata/1-s2.0-S0092867419312735-mmc2.xlsx"
# Isolate 
ISOLATE_METADATA ='data/1_AnvioPrep/GenomeMetadata/mesopelagic_genome.tsv'  
ISOLATE_GENOME_DIR = '/orcd/data/chisholm/002/hstor001/nvo/projects/25_Allison_PacBio_GenomeClosing/GenomeAssembly-Snakemake/PostSnakemake/ObtainGenomePath/data/genomes'
#GORG-DARK
GORGDARK_DIR = "/orcd/data/chisholm/002/hstor001/nvo/projects/25_PST_GORGDark_Benchmarking/1.ObtainGenomes/GORG-Dark/ProSynGenomes/"
GORGDARK_METADATA = "/orcd/data/chisholm/002/hstor001/nvo/projects/25_PST_GORGDark_Benchmarking/2.PrepGenomeDB/data/1.Inputs/GORG-Dark_Pro_Syn_Classification.csv"
GORGDARK_COMPLETENESS = "data/1_AnvioPrep/GenomeMetadata/GORG-DARK-SAG.tsv"

## OUTPUT ## 
GENOME_OUTDIR = "data/1_AnvioPrep/HLII_genomes"


def hardlink(source, destination):
    """
    """
    try:
        os.link(source, destination)
    except Exception as e:
        print(f'Error hardlinking source: {source}')
        print(f'Error: {e}')

    return True 


def subset_GORG_tropics(dark_count, dark_median, min_completenesss, max_completenesss):
    """
    inputs: 
        - dark_count: number of GORG Dark HLII genomes 
        - dark_median: median completeness of gorg dark HLII genomes 
    """
    out_fpath = "data/1_AnvioPrep/GenomeMetadata/filtered_GORG_tropics.tsv"

    # if file already exists, skip this function 
    if os.path.exists(out_fpath):
        return True 

    # import and obtain list of PST genomes 
    df = pd.read_table(PST_METADATA)
    genomes = df['Genome'].values.tolist()

    # obtain PST SAG completeness 
    SAG_df = pd.read_excel(GORGTROPICS_COMPLETENESS, sheet_name='SAGs')[['SAG', 'Genome completeness (%)']]
    SAG_df = SAG_df.rename(columns={'SAG': 'Genome'})
    SAG_df = SAG_df[SAG_df['Genome'].isin(genomes)]  

    # filter to keep min-max range the same as tropics 
    SAG_df = SAG_df[
        (SAG_df['Genome completeness (%)'] > min_completenesss)
        & (SAG_df['Genome completeness (%)'] < max_completenesss)
    ]

    tropics_median = 0
    while int(tropics_median) != int(dark_median):
        # randomly subset rows from df 
        subset_df = SAG_df.sample(
            n=dark_count
        )

        tropics_median = subset_df['Genome completeness (%)'].median()

    subset_df.to_csv(out_fpath, sep='\t', index=False)

    return True 


def obtain_mesopelagic():
    """
    """
    # init list to store metadata dfs 
    dfs = [] 

    ### GORG DARK ###
    # obtain GORG-DARK genome metadata 
    df = pd.read_csv(GORGDARK_METADATA)
    df = df[
        (df['genus'] == 'Prochlorococcus')
        & (df['clade'] == 'HLII-HLVI')
    ]
    df = df[['SAG']]
    df = df.rename(columns={
        'SAG': 'Genome', 
    })

    dfs.append(df)

    # hardlink GORG-DARK 
    genomes = df['Genome'].values.tolist()
    print(f"Number of GORG-DARK HLII SAGs: {len(genomes)}")

    for fpath in Path(GORGDARK_DIR).glob('*'):
        genome_name = fpath.stem
        if genome_name not in genomes:
            continue

        source = fpath 
        destination = f'{GENOME_OUTDIR}/{genome_name}.fna'
        hardlink(source, destination)

    # obtain median GORG DARK completeness 
    completeness_df = pd.read_table(GORGDARK_COMPLETENESS)[['SAG', 'completeness_CheckM1']]
    completeness_df = completeness_df[completeness_df['SAG'].isin(genomes)]
    median_completenesss = completeness_df['completeness_CheckM1'].median()
    print(f'GORG-DARK median completeness = {median_completenesss}\n')

    # obtain min and max completeness 
    min_completenesss = completeness_df['completeness_CheckM1'].min()
    max_completenesss = completeness_df['completeness_CheckM1'].max()

    # filter GORG-Tropics genomes for euphotic genome set downstream 
    subset_GORG_tropics(len(genomes), median_completenesss, min_completenesss, max_completenesss)

    ## ISOLATE DATA ## 
    # obtain metadata 
    df = pd.read_table(ISOLATE_METADATA)
    df = df.map(lambda x: x.strip() if isinstance(x, str) else x)

    # remove rows that are not PacBio Genomes
    df = df.dropna(subset=['BMC barcode'])

    # col rename 
    df = df.rename(columns={
        'Genome Clade/grade': 'Clade', 
        'Enrichment ID': 'Genome', 
    })

    # filter for HLII 
    df = df[df['Clade'] == 'HLII']
    df = df[['Genome']]
    print(f"Number of isolate genomes: {len(df)}")

    dfs.append(df)

    # hardlink genomes 
    for index, row in df.iterrows():
        genome_name = row['Genome'] 

        source = [str(fpath) for fpath in Path(ISOLATE_GENOME_DIR).glob(f'*{genome_name}*')][0]
        destination = f'{GENOME_OUTDIR}/{genome_name}.fna'
        hardlink(source, destination)

    ## COMBINE ISOLATE + SAG DATA ## 
    df = pd.concat(dfs)
    df['genome_type'] = "mesopelagic"
    print(df)

    return df 


def obtain_euphotic():
    """
    """
    # obtain list of genomes to keep (out of all PST genomes)
    genomes = [] 

    # high qual genomes to filter 
    high_qual_df = pd.read_table(PST_LIST)
    high_qual_df = high_qual_df[high_qual_df['Clade'] == 'HLII-HLVI']
    # randomly subset to obtain same number as meso dataset
    high_qual_df = high_qual_df.sample(
        n=3, random_state=10
    )
    print(f"Number of high quality PST HLII genomes: {len(high_qual_df)}")
    genomes.extend(high_qual_df['Genome'].values.tolist())

    # obtain SAGs
    SAG_df = pd.read_table("data/1_AnvioPrep/GenomeMetadata/filtered_GORG_tropics.tsv")
    genomes.extend(SAG_df['Genome'].values.tolist())

    df = pd.concat(
        [
            high_qual_df[['Genome']], 
            SAG_df[['Genome']]
        ]
    )

    df['genome_type'] = 'euphotic'

    # hardlink genomes 
    for genome_name in genomes:
        source = f'{PST_GENOME_DIR}/{genome_name}.fna'
        destination = f'{GENOME_OUTDIR}/{genome_name}.fna'
        hardlink(source, destination)

    return df 


def main():
    Path(GENOME_OUTDIR).mkdir(parents=True, exist_ok=True)

    # obtain mesopelagic genomes 
    meso_df = obtain_mesopelagic()

    # obtain euphotic genomes 
    euphotic_df = obtain_euphotic()

    # combine 
    df = pd.concat([meso_df, euphotic_df])
    df.to_csv('data/1_AnvioPrep/HLII_genomes.tsv', sep='\t', index=False)

    # save genomes into list for anvio contig db prep 
    # split into multiple files for parallel processing 
    Path('data/1_AnvioPrep/AnvioInputGenomeLists').mkdir(exist_ok=True, parents=True)
    for index, df in enumerate(np.array_split(df, 5)):
        df[['Genome']].to_csv(f'data/1_AnvioPrep/AnvioInputGenomeLists/{index}.tsv', header=False, sep='\t', index=False)


main()