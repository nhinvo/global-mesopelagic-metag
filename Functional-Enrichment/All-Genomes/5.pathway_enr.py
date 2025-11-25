"""
1. Module completeness (percentage)
2. Presence/absence of each module ID/accession (e.g. M00001)
    - manwhitney: [1/0 list for each module for eup genomes] vs. [1/0 list for each module for meso genomes] 
3. Relative pathway gene fraction 
    - number of genes in the pathway / total number of genes in the genome (RPGF)
        - example: 
            - 2 modules (M00001, M00002) present in "Central carbohydrate metabolism" in a genome of 200 genes --> 2/2000
            - 11 modules present --> 11/2000
    - for each module: [list of relative values for euphotic genomes] vs. [list of relative values for meso genomes]
        - man whitney on this 
"""
from pathlib import Path 
import pandas as pd 
from scipy.stats import mannwhitneyu
from scipy import stats

OUTDIR = "data/KEGG/KEGG_Module_parsed"
Path(OUTDIR).mkdir(exist_ok=True, parents=True)

def parse_module_data(fpath):
    """
    """
    # if output file already exists, import instead of process 
    out_fpath = "data/KEGG_Module.tsv"
    if Path(out_fpath).is_file():
        df = pd.read_table(out_fpath)

        return df 
    
    # else, process input 

    # init dict to store final data
    data = {
        'module_name': [], 
        'accession': [], 
        'description': [], 
    }

    with open(fpath) as file:
        # go through lines in file 
        for line in file:
            line = line.strip()
            
            # if no tab in line - line = module name 
            if not '\t' in line:
                module_name = line
                continue 

            if '\t' in line:
                components = line.split('\t')

                data['module_name'].append(module_name)
                data['accession'].append(components[0])
                data['description'].append(components[1])

    df = pd.DataFrame(data)
    df.to_csv(out_fpath, sep='\t', index=False)

    return df


def import_anvio_output(fpath):
    """
    Import Anvio gene annotation output. 
    Returns a df with columns: ['gene_cluster_id', 'genome_name', 'KEGG_Module_ACC']
        - Duplicates removed 
    """
    df = pd.read_table(
        fpath, 
        usecols = ['gene_cluster_id', 'genome_name', 'EGGNOG_KEGG_KO']
    )

    # explode accession (1 gene cluster can have multiple accessions)
    df['EGGNOG_KEGG_KO'] = df['EGGNOG_KEGG_KO'].str.split(', ') 
    df = df.explode('EGGNOG_KEGG_KO')

    # group by genome name and process
    groups = df.groupby(['genome_name'])

    # list to store output 
    dfs = [] 

    for index, gdf in groups:
        gdf = gdf.drop_duplicates()
        dfs.append(gdf)

    df = pd.concat(dfs)
    print(df.head(2))

    return df


def q1(df, module_df, samples_df):
    """
    Q1. Module completeness (percentage) & ManWhitneyU test 
    """
    # 1. obtain module completeness 
    data = {
        'genome': [], 
        'module_name': [], 
        'percent_module_complete': [], 
        'accessions_present': [], 
        'accessions_absent': [],  
        'gene_cluster_in_module': [], 
        'gene_cluster_in_module_list': [],
    }

    # group by genome then module 
    genome_groups = df.groupby(['genome_name'])
    for index, gdf in genome_groups:
        genome_name = index[0]

        # merge with module data 
        gdf = pd.merge(gdf, module_df, on=['accession'], how='outer')
        gdf['genome_name'] = gdf['genome_name'].fillna(genome_name)
        gdf['module_name'] = gdf['module_name'].fillna("No Module Assignment/Annotation")

        module_groups = gdf.groupby('module_name')
        for index, mdf in module_groups:
            module_name = index

            gene_cluster_in_module = mdf[(mdf['gene_cluster_id'].notnull())].copy()

            # remove duplicate accessions (multiple gene clusters per module)
            mdf = mdf.drop_duplicates(subset=['accession'])

            # calculate "completeness"
            present = mdf[mdf['gene_cluster_id'].notnull()].copy()
            absent = mdf[mdf['gene_cluster_id'].isnull()].copy()
            percent_complete = (len(present) / (len(present) + len(absent))) * 100

            data['genome'].append(genome_name)
            data['module_name'].append(module_name)
            data['percent_module_complete'].append(percent_complete)
            data['accessions_present'].append(present['accession'].values.tolist())
            data['accessions_absent'].append(absent['accession'].values.tolist())
            data['gene_cluster_in_module'].append(len(gene_cluster_in_module))
            data['gene_cluster_in_module_list'].append(gene_cluster_in_module['gene_cluster_id'].values.tolist())


    df = pd.DataFrame(data)
    print(df.head(2))

    # merge with sample metadata 
    df = pd.merge(df, samples_df, on=['genome'])

    # 2. perform "enrichment"
    enrichment = {
        'module_name': [], 
        'mean_euphotic_completeness': [], 
        'mean_mesopelatic_completeness': [], 
        'p_value_mannwhitneyu': [], 
        'euphotic_completeness': [], 
        'mesopelatic_completeness': [], 
    }

    module_groups = df.groupby(['module_name'])

    for index, mdf in module_groups:
        module_name = index[0]

        euphotic_percentages = mdf['percent_module_complete'].values.tolist()
        mesopelatic_percentages = mdf['percent_module_complete'].values.tolist()

        # obtain mean 
        euphotic_mean = sum(euphotic_percentages) / len(euphotic_percentages)
        meso_mean = sum(mesopelatic_percentages) / len(mesopelatic_percentages)

        # perform stats on coverages 
        stat, p_value = mannwhitneyu(euphotic_percentages, mesopelatic_percentages)

        enrichment['module_name'].append(module_name)
        enrichment['mean_euphotic_completeness'].append(euphotic_mean)
        enrichment['mean_mesopelatic_completeness'].append(meso_mean)
        enrichment['p_value_mannwhitneyu'].append(p_value)
        enrichment['euphotic_completeness'].append(euphotic_percentages)
        enrichment['mesopelatic_completeness'].append(mesopelatic_percentages)

    enrichment_df = pd.DataFrame(enrichment)

    # p-value correction 
    enrichment_df['adjusted_p_value_bonferroni'] = enrichment_df['p_value_mannwhitneyu']*len(enrichment_df)
    enrichment_df['adjusted_p_value_fdr'] = stats.false_discovery_control(enrichment_df['p_value_mannwhitneyu'])

    with pd.ExcelWriter(f'{OUTDIR}/percent_complete.xlsx') as writer:
        enrichment_df.to_excel(writer, sheet_name="enrichment", index=False)
        df.to_excel(writer, sheet_name="data", index=False)


def annot_check(df, annot_acc_col):
    """
    """
    # group by genome name
    groups = df.groupby(['genome_name'])

    # list to store output 
    data = {
        'genome_name': [], 
        'annotation_type': [], 
        'total_gene_count': [], 
        'gene_with_annot_count': [], 
        'percent_gene_with_annot': [], 
    }

    for index, gdf in groups:
        genone_name = index[0]

        gdf = gdf.drop_duplicates()
        gdf = gdf.drop_duplicates(subset=['gene_cluster_id'])

        # obtain values
        total = len(gdf)
        with_annot = len(gdf[gdf[annot_acc_col].notnull()])
        percent = (with_annot / total) * 100 


        data['genome_name'].append(genone_name)
        data['annotation_type'].append(annot_acc_col)
        data['total_gene_count'].append(total)
        data['gene_with_annot_count'].append(with_annot)
        data['percent_gene_with_annot'].append(percent)

    df = pd.DataFrame(data)
    df.to_excel(f'data/KEGG/{annot_acc_col}_check.xlsx', index=False)

def main():
    # parse KEGG Module data from web - links accession to description 
    module_df = parse_module_data("data/KEGG/KEGG_Module.txt")
    print(module_df.head(2))

    # obtain genome metadata (which depth group)
    samples_df = pd.read_table("data/Anvio_wd/Anvio_subset1/samples.tsv", names=['genome', 'group'], header=0)

    # table that maps KEGG ko to module accessions 
    kegg_df = pd.read_table('data/KEGG/KEGG_link_ko_module.tsv', names=['accession', 'EGGNOG_KEGG_KO'])
    kegg_df['accession'] = kegg_df['accession'].str.split(':').str[-1]
    print(kegg_df.head(2))

    # import raw anvio annot data 
    df = import_anvio_output("data/Anvio_wd/Anvio_subset1/SUMMARY/Anvio_subset1_gene_clusters_summary.txt")
    annot_check(df, 'EGGNOG_KEGG_KO')

    # merge to obtain module accessions  
    df = pd.merge(df, kegg_df, on=['EGGNOG_KEGG_KO'], how='left')
    annot_check(df, 'accession')

    # Q1. Module completeness (percentage) & stat test 
    q1(df, module_df, samples_df)

    # Q2. 2. Presence/absence of each module ID/accession (e.g. M00001)


main()