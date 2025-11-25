"""
"""
import os 
from pathlib import Path
import pandas as pd  
import numpy as np
from sklearn.decomposition import PCA
import seaborn as sns 
import matplotlib.pyplot as plt 


SAMPLES_TSV = "../../coverage-smk/inputs/samples.tsv"
NORMALIZED_GENE_COV = "data/normalized_coverage_pca.tsv"

DEPTH_GROUP_PALETTE = dict(euphotic="#FCB305", mesopelagic="#03005B")


def zscore_gene_cov(df):
    """
    """
    # obtain list of cycogs 
    cycogs = df['cycog_iid'].unique()

    # groupby samples and perform zscore normalization 
    sample_groups = df.groupby(['sample', 'clade'])

    dfs = [] 
    for index, sdf in sample_groups:
        # obtain sample metadata (for new rows later)

        # add cycog_iid to df if not present in sample and make their cov 0 
        sdf = sdf.set_index('cycog_iid').reindex(index=cycogs).reset_index()
        sdf['normalized_gene_coverage'] = sdf['normalized_gene_coverage'].fillna(0)

        # fill in values for new cycog rows
        sdf['sample'] = index[0]
        sdf['clade'] = index[1]

        # zscore normalize
        sdf['zscore_normalized_gene_coverage'] = (
            (sdf['normalized_gene_coverage'] - sdf['normalized_gene_coverage'].mean())
            / sdf['normalized_gene_coverage'].std()
        )

        dfs.append(sdf)

    df = pd.concat(dfs)

    return df 


def import_normalized_data(fpath, sdf):
    """
    """
    df = pd.read_table(fpath)
    df = df.rename(columns={'sname': 'sample'})

    return df 


def plot_PCA(df, pca, figsize, hue, style, title, outfpath, size=30, palette="tab10"):
    """
    """
    fig, ax = plt.subplots(figsize=figsize, layout="tight")

    # plot based on params 
    if hue and style:
        sns.scatterplot(
            data=df, x="PC1", y="PC2", 
            hue=hue, style=style, 
            s=size, palette=palette, 
            ax=ax
        )

    if hue and not style:
        sns.scatterplot(
            data=df, x="PC1", y="PC2", 
            hue=hue, 
            s=size, palette=palette, 
            ax=ax
        )

    if style and not hue:
        sns.scatterplot(
            data=df, x="PC1", y="PC2", 
            style=style, 
            s=size, palette=palette, 
            ax=ax
        )

    # title 
    plt.title(title)
    # axis titles 
    var_exp = pca.explained_variance_ratio_ * 100  # convert to %
    plt.xlabel(f'PC1 ({var_exp[0]:.2f}%)')
    plt.ylabel(f'PC2 ({var_exp[1]:.2f}%)')

    # legend 
    ax.legend(loc='center left', bbox_to_anchor=(1, 0.5))

    fig.savefig(outfpath) 
    plt.close()


def perform_pca(df, sdf, figsize, hue, style, title, out_fpath, fname, size=30, palette="tab10"):
    """
    """
    df = zscore_gene_cov(df)
    df = pd.merge(sdf[['sample', 'Cruise_ID', 'depth_group']], df, on='sample', how='inner')

    # obtain PCA features (all cycog_iid)
    features = df['cycog_iid'].unique()

    # reformat df (long to wide - new column headers that are cycog_iid)
    df = df.pivot(
        index=['clade', 'sample', 'depth_group', 'Cruise_ID'],
        columns='cycog_iid', 
        values='zscore_normalized_gene_coverage',
    ).reset_index().rename_axis(None, axis=1)

    meso_count = len(df[df['depth_group'] == 'mesopelagic'])
    euphotic_count = len(df[df['depth_group'] == 'euphotic'])
    if (meso_count < 1) or (euphotic_count < 1):
        return False

    # create col to map to pca_df 
    df = df.assign(mapping=df["clade"]+"_"+df["sample"])

    # perform PCA 
    pca = PCA(n_components=2)
    components = pca.fit_transform(df[features])
    pca_df = pd.DataFrame(
        components, index=df["mapping"], 
        columns= [f"PC{i}" for i in range(1, components.shape[1]+1)]
    ).reset_index()

    # merge with annotation 
    df = pd.merge(df, pca_df, on=['mapping'], how='left')

    # obtain loadings 
    loadings = pca.components_.T * np.sqrt(pca.explained_variance_)
    loadings_df = pd.DataFrame(loadings, columns=['PC1', 'PC2'], index=features)
    loadings_df = loadings_df.reset_index().rename(columns={'index': 'cycog_iid'})
    loadings_df['PC1_abs'] = loadings_df['PC1'].abs()
    loadings_df['PC2_abs'] = loadings_df['PC2'].abs()
    loadings_df.to_csv(f'data/loadings/{fname}.tsv', sep='\t', index=False)

    # # plot 
    # plot_PCA(
    #     df, pca, figsize, 
    #     hue, style, title,
    #     out_fpath, 
    #     size, palette, 
    # )

    return True 


def pca_all_cruiseid(df, samples_df):
    """
    """
    outdir = 'data/plots/all_cruises'
    Path(outdir).mkdir(exist_ok=True, parents=True)

    loading_outdir = 'data/loadings'
    Path(loading_outdir).mkdir(exist_ok=True, parents=True)

    # plot each clade in each cruise 
    df = pd.merge(samples_df[['sample', 'Cruise_ID']], df, on='sample', how='inner')
    site_groups = df.groupby(['Cruise_ID', 'clade'], sort=False)

    for index, sdf in site_groups:            
        sdf = sdf.drop(columns=['Cruise_ID'])

        perform_pca(
            df=sdf, sdf=samples_df, 
            figsize=(8, 6), hue='depth_group', style='', 
            title=f'Site: {index[0]} - Clade: {index[1]}',   
            palette=DEPTH_GROUP_PALETTE, size=100,
            out_fpath=f'{outdir}/{index[0]}-{index[1]}.png',  
            fname = f'{index[0]}-{index[1]}',  
        )

def pca_XB_individual(df, samples_df):
    """
    """
    outdir = 'data/plots/xb_cruise'
    Path(outdir).mkdir(exist_ok=True, parents=True)

    # plot each clade in XB 
    df = pd.merge(samples_df[['sample', 'Cruise_ID']], df, on='sample', how='inner')
    df = df[df['Cruise_ID'].str.contains('XB')]
    site_groups = df.groupby(['Cruise_ID', 'clade'], sort=False)

    for index, sdf in site_groups:
        sdf = sdf.drop(columns=['Cruise_ID'])

        perform_pca(
            df=sdf, sdf=samples_df, 
            figsize=(8, 6), hue='depth_group', style='', 
            title=f'Site: {index[0]} - Clade: {index[1]}',   
            palette=DEPTH_GROUP_PALETTE, size=100,
            out_fpath=f'{outdir}/{index[0]}-{index[1]}.png',  
        )

def pca_XB_together(df, samples_df):
    """
    """
    outdir = 'data/plots/xb_cruise'
    Path(outdir).mkdir(exist_ok=True, parents=True)

    # plot each clade in XB 
    df = pd.merge(samples_df[['sample', 'Cruise_ID']], df, on='sample', how='inner')
    df = df[df['Cruise_ID'].str.contains('XB')]
    site_groups = df.groupby(['clade'], sort=False)

    for index, sdf in site_groups:
        sdf = sdf.drop(columns=['Cruise_ID'])

        perform_pca(
            df=sdf, sdf=samples_df, 
            figsize=(8, 6), hue='depth_group', style='', 
            title=f'All XB - Clade: {index[0]}',   
            palette=DEPTH_GROUP_PALETTE, size=100,
            out_fpath=f'{outdir}/XB-{index[0]}.png',  
            fname=f'XB-{index[0]}',  
        )


def main_pca(df, samples_df):
    """
    """
    pca_all_cruiseid(df, samples_df)

    # pca_XB_individual(df, samples_df)

    pca_XB_together(df, samples_df)


def main():
    # import samples df 
    samples_df = pd.read_table(SAMPLES_TSV)
    samples_df.loc[samples_df['Cruise_ID'].str.contains('HOT'), 'Cruise_ID'] = 'HOT'

    # import normalized gene cov 
    df = import_normalized_data(NORMALIZED_GENE_COV, samples_df)

    # perform pca
    main_pca(df, samples_df)
    

main()