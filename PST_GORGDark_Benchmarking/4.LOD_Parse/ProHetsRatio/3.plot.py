"""
y = [Misclassified Pro : Classified Pro]
x = [Classified Pro : Total Classified] Ratio
"""
import pandas as pd 
from pathlib import Path 
import matplotlib.pyplot as plt 
from matplotlib.ticker import MultipleLocator

def main():
    df = pd.read_table('data/summary_parsed_data.tsv')

    # sort df by classified pro/syn ratio 
    df = df.sort_values(by=['ProAbundance_mean'], ascending=False)

    # split df into 2, full df and df with x<0.4
    dfs = [df, df[df['ProAbundance_mean'] < 0.005].copy()]

    # plotting 
    fig, axes = plt.subplots(2, 1, figsize=(5, 6)) # (w, h)

    for i, plot_df in enumerate(dfs):
        # obtain x and y 
        x = plot_df['ProAbundance_mean']
        y = plot_df['misclassified_Pro_rate_mean']
        error_y = plot_df['misclassified_Pro_rate_std']
        error_x = plot_df['ProAbundance_std']

        # plotting 
        axes[i].errorbar(x, y, yerr=error_y, xerr=error_x, fmt='-o')

        # lines
        axes[i].axhline(y=0.1, color='grey', linestyle='--', linewidth=1, alpha=0.5)
        axes[i].axvline(x=0.003, color='grey', linestyle='--', linewidth=1, alpha=0.5)

        plt.xticks(rotation=90)
        axes[i].yaxis.set_major_locator(MultipleLocator(0.1))

        # titles
        if i == 0:
            axes[i].set_title("Prochlorococcus Abundance vs. \n Misclassification Rates")
        if i == 1: 
            axes[i].set_xlabel("Prochlorococcus Abundance", fontsize=10)
            
    fig.supylabel("Prochlorococcus Misclassification Rate", fontsize=10)

    plt.tight_layout()  

    plt.savefig('data/pro_abundance.png')
    plt.savefig(f'data/pro_abundance.svg', format='svg', transparent=True)


main()