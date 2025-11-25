"""
Note: "FastANI reports ANI for genomes related within ~80 - 100% nucleotide identity range. Otherwise no output is given"
"""
import pandas as pd 
from pathlib import Path 
import numpy as np 
import scipy.cluster.hierarchy as hc
import matplotlib.pyplot as plt
import seaborn as sns 
from matplotlib.colors import BoundaryNorm
from matplotlib.colors import LinearSegmentedColormap as LSC
from seaborn.matrix import ClusterGrid
from matplotlib.patches import Patch

# clade colors for plots 
CLADE_COLORS = {
    'AMZ-I': '#953553',
    'AMZ-II': '#98ff98',
    'AMZ-III': '#40E0D0', 
    'HLI': "#008000",  
    'HLII-HLVI': "#fdc60d",  
    'HLII': "#ffce47",  
    'HLVI': "#ff9747",  
    'LLI': "#6495ED",  
    'LLII-LLIII': "#DA70D6",  
    'LLII': "#e096d0",  
    'LLIII': "#c696e0",  
    'LLIV': "#FF3131",  
    'LLVII': "#00008B",  
    'LLVIII': '#F4A384',  
    'HLIII-HLIV': "#FF7518",  
    'HLIII': "#56cedb",  
    'HLIV': "#56db9f",  
}

# depth colors for plot 
DEPTH_GROUP_COLORS = dict(euphotic="#FCB305", mesopelagic="#03005B")

def obtain_colormap_dict(df, df_cols, index_col):
    """
    """
    df = df.drop_duplicates(subset=[index_col])
    color_map = df[df_cols].set_index(index_col).to_dict(orient='index')
    color_map = {key: list(value_dict.values())[0] for key, value_dict in color_map.items()}

    return color_map

def obtain_colors():
    """
    """
    # import genome metadata (maps genomes to clade and type)
    df = pd.read_table("../../GenomeDir/genome_metadata.tsv")

    # rename cols 
    df = df.rename(columns={'genome_type': 'Type'})

    # map clade and mes/eup colors 
    df['clade_color'] = df['Clade'].map(CLADE_COLORS)
    df['type_color'] = df['Type'].map(DEPTH_GROUP_COLORS)

    # obtain dicts that map colors 
    clade_color_map = obtain_colormap_dict(df, ['Genome', 'clade_color'], 'Genome')
    type_color_map = obtain_colormap_dict(df, ['Genome', 'type_color'], 'Genome')
    clade_legend_color_map = obtain_colormap_dict(df, ['Clade', 'clade_color'], 'Clade')
    type_legend_color_map = obtain_colormap_dict(df, ['Type', 'type_color'], 'Type')

    return (clade_color_map, type_color_map, clade_legend_color_map, type_legend_color_map)


def clustermap(df, v_min, colormap_tuple, out_fpath):
    """
    """
    # pivot df for clustermap 
    df = df.pivot(
        index='query', 
        columns='reference', 
        values='ANI'
    ).reset_index().rename_axis(None, axis=1).set_index('query')

    # fill empty rows (<70 ANI) with 0 
    df = df.fillna(0)

    # plot params 
    annotation = False
    cmap_gamma = 1.0
    cmap_colors = ["lime", "yellow", "red"]
    cmap_ranges = None
    if isinstance(cmap_colors, str):
        cmap_colors: list[str] = cmap_colors.split(",")

    if isinstance(cmap_ranges, str):
        cmap_ranges: list[float] = list(map(float, cmap_ranges.split(",")))
    if cmap_ranges is None:
        mycmap = LSC.from_list("mycmap", cmap_colors, gamma=cmap_gamma)
        opts = dict()
    else:
        N = len(cmap_ranges) - 1
        mycmap = LSC.from_list("mycmap", cmap_colors, gamma=cmap_gamma, N=N)
        opts = dict(norm=BoundaryNorm(cmap_ranges, N))
    mycmap.set_under("lightgrey")

    # unpack colormap tuples 
    clade_color_map, type_color_map, clade_legend_color_map, type_legend_color_map = colormap_tuple

    # determine row_colors and col_colors based on clade 
    row_genomes = df.index  # genome order in row  
    row_clade_colors = row_genomes.map(clade_color_map)
    row_type_colors = row_genomes.map(type_color_map)

    col_genomes = df.columns  # genome order in column 
    col_clade_colors = col_genomes.map(clade_color_map)
    col_type_colors = col_genomes.map(type_color_map)


    # determine figsize based on df 
    figsize = (len(df)/5.5, len(df)/5.5) if len(df)>50 else (10, 10)

    # plotting 
    plot_obj = sns.clustermap(
        df, 
        method="average",
        annot=annotation, 
        vmin=v_min,
        vmax=100,
        row_colors=[row_clade_colors, row_type_colors], 
        col_colors=[col_clade_colors, col_type_colors], 
        tree_kws={"linewidths": 1.5},
        cmap=mycmap,
        dendrogram_ratio=0.15, 
        yticklabels=True,
        xticklabels=True,
        figsize=figsize, 
    )

    # legend 
    clade_handles = [Patch(facecolor=clade_legend_color_map[name]) for name in clade_legend_color_map]
    plt.legend(clade_handles, clade_legend_color_map, title='Clades',
            bbox_to_anchor=((1.05, 0.9)), bbox_transform=plt.gcf().transFigure, loc='upper left')

    # plot title 
    plot_obj.fig.suptitle(f"Average Nucleotide Identity (ANI) Clustering - {out_fpath.split('/')[-1].split('_')[0]}", fontsize=14, y=1.02)

    # save plot 
    plot_obj.savefig(out_fpath)


def main():
    outdir = 'data/ANI_clustermap'
    Path(outdir).mkdir(exist_ok=True, parents=True)

    # import clade data to create color map 
    colormap_tuple = obtain_colors()

    # import data 
    df = pd.read_table('data/fastANI.tsv')
    v_min = df['ANI'].min() 
    print(v_min)  # = 77.2173, pyANI has lower value so use that instead 
    v_min = 69.15463372

    # 1. plot all genomes 
    clustermap(
        df, v_min, colormap_tuple,
        f'{outdir}/all_fastANI.png'
    )

    # 2. plot each clade 
    groups = df.groupby(['query_clade'])
    for index, gdf in groups:
        if len(gdf) < 2: 
            continue 

        # obtain query clade 
        clade = index[0]

        # filter ref clade 
        gdf = gdf[gdf['reference_clade'] == clade].copy()

        clustermap(
            gdf, v_min, colormap_tuple,
            f'{outdir}/{clade}_fastANI.png'
        )


main()