import pandas as pd 
from pathlib import Path 
from scipy.stats import mannwhitneyu
from scipy import stats

NORMALIZED_COVERAGE = "data/normalized_coverage_pca.tsv"
SAMPLES_TSV = "../../coverage-smk/inputs/samples.tsv"
ENRICHMENT_OUTPUT = "../../Functional-Enrichment/HLII-HLVI-Genomes/HLII-HLVI-1/data/2_AnvioRun/functional_enrichment/parsed_enrichment.tsv"
ENRICHMENT_GENOMES = "../../Functional-Enrichment/HLII-HLVI-Genomes/HLII-HLVI-1/data/2_AnvioRun/SUMMARY/genome_cluster.tsv"

def import_loadings():
    """
    """
    datasets = ['HOT-HLII-HLVI.tsv', 'MH_141-HLII-HLVI.tsv', 'XB-HLII-HLVI.tsv']

    dfs = [] 
    for fname in datasets:
        fpath = f'data/loadings/{fname}'
        dataset = fname.split('.')[0]
        
        df = pd.read_table(fpath)

        df['dataset'] = dataset

        dfs.append(df)

    df = pd.concat(dfs)

    return df 


def import_enrichment():
    """
    """
    df = pd.read_table(ENRICHMENT_OUTPUT)
    df = df[df['Annotation Type'] == 'CyCOGv6']
    df = df.rename(columns={'accession': 'cycog_iid'})

    return df 

def import_coverage():
    """
    """
    # import sample metadata 
    sdf = pd.read_table(SAMPLES_TSV)[['sample', 'depth_group', 'Cruise_ID']]
    sdf = sdf.rename(columns={
        'sample': 'sname', 
        'Cruise_ID': 'dataset', 
    })
    sdf.loc[sdf['dataset'].str.contains('HOT'), 'dataset'] = 'HOT-HLII-HLVI'
    sdf.loc[sdf['dataset'].str.contains('MH_141'), 'dataset'] = 'MH_141-HLII-HLVI'
    sdf.loc[sdf['dataset'].str.contains('XB'), 'dataset'] = 'XB-HLII-HLVI'

    # import coverage data 
    df = pd.read_table(NORMALIZED_COVERAGE)

    # combine 
    df = pd.merge(df, sdf, on=['sname'], how='left')

    # filter for HLII only 
    df = df[df['clade'] == 'HLII-HLVI']

    # for each dataset, add cycog_iid to df if not present in sample & make their cov 0
    groups = df.groupby(['dataset'])

    dfs = [] 
    for index, gdf in groups:
        # skip datasets not of interest 
        if index[0] not in ['HOT-HLII-HLVI', 'MH_141-HLII-HLVI', 'XB-HLII-HLVI']:
            continue 

        # obtain list of cycogs in this dataset 
        cycogs = gdf['cycog_iid'].unique()

        # groupby samples and add cycogs 
        sample_groups = gdf.groupby(['sname', 'clade', 'depth_group', 'dataset'])
        for index, sdf in sample_groups:
            sdf = sdf.set_index('cycog_iid').reindex(index=cycogs).reset_index()

            # fill in values for new cycog rows
            sdf['normalized_gene_coverage'] = sdf['normalized_gene_coverage'].fillna(0)
            sdf['sname'] = index[0]
            sdf['clade'] = index[1]
            sdf['depth_group'] = index[2]
            sdf['dataset'] = index[3]

            dfs.append(sdf)

    df = pd.concat(dfs)

    # obtain mean coverage 
    groups = df.groupby(['cycog_iid', 'dataset'])

    coverage_data = {
        'cycog_iid': [], 
        'dataset': [], 
        'euphotic_mean_coverage': [], 
        'mesopelagic_mean_coverage': [], 
        'coverage_diff': [], 
        'p_value_mannwhitneyu': [], 
        'euphotic_coverage_values': [], 
        'meso_coverage_values': [], 
    }

    for index, gdf in groups:
        # obtain coverage values 
        euphotic_coverage = gdf[gdf['depth_group']=='euphotic']['normalized_gene_coverage'].values.tolist()
        meso_coverage = gdf[gdf['depth_group']=='mesopelagic']['normalized_gene_coverage'].values.tolist()

        if len(euphotic_coverage)==0 or len(meso_coverage)==0:
            continue

        # perform stats on coverages 
        stat, p_value = mannwhitneyu(euphotic_coverage, meso_coverage)

        # obtain mean 
        euphotic_mean_cov = sum(euphotic_coverage) / len(euphotic_coverage)
        meso_mean_cov = sum(meso_coverage) / len(meso_coverage)

        coverage_data['cycog_iid'].append(index[0])
        coverage_data['dataset'].append(index[1])
        coverage_data['euphotic_mean_coverage'].append(euphotic_mean_cov)
        coverage_data['mesopelagic_mean_coverage'].append(meso_mean_cov)
        coverage_data['coverage_diff'].append(meso_mean_cov - euphotic_mean_cov)
        coverage_data['p_value_mannwhitneyu'].append(p_value)
        coverage_data['euphotic_coverage_values'].append(euphotic_coverage)
        coverage_data['meso_coverage_values'].append(meso_coverage)
        
    df = pd.DataFrame(coverage_data)

    # p-value correction 
    df['adjusted_p_value_bonferroni'] = df['p_value_mannwhitneyu']*len(df)
    df['adjusted_p_value_fdr'] = stats.false_discovery_control(df['p_value_mannwhitneyu'])

    return df


def import_genomes():
    """
    """
    df = pd.read_table(ENRICHMENT_GENOMES)

    return df 


def main():
    # import loadings 
    loadings_df = import_loadings()

    # enrichment data 
    enrichment_df = import_enrichment()

    # import cycog coverage 
    coverage_df = import_coverage()

    # import genome presence data 
    genomes_df = import_genomes()

    # merge the all dfs 
    df = pd.merge(loadings_df, coverage_df, on=['cycog_iid', 'dataset'], how='inner')
    df = pd.merge(df, enrichment_df, on='cycog_iid', how='inner')
    df = pd.merge(df, genomes_df, on='cycog_iid', how='inner')

    # save output loading tables 
    Path('data/loadings_xlsx').mkdir(exist_ok=True, parents=True)

    # sort by PC1
    df = df.sort_values(by=['PC1_abs', 'adjusted_p_value_fdr'], ascending=[False, True])
    df.to_excel('data/loadings_xlsx/HLII-HLVI_loadings_all.xlsx', index=False)

    # # save filtered version 
    # df = df.sort_values(by=['coverage_diff', 'PC1_abs'], ascending=[True, False])
    # df.head(100).to_excel('data/loadings_xlsx/HLII-HLVI_loadings_bottom100_cov_diff.xlsx', index=False)

main()