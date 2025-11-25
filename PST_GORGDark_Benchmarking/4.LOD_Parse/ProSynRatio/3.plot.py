"""
y = [Misclassified Pro : Classified Pro]
x = [Classified Pro : Classified Syn] Ratio
"""
import pandas as pd 
from pathlib import Path 
import matplotlib.pyplot as plt 
from matplotlib.ticker import MultipleLocator

def main():
    df = pd.read_table('data/summary_parsed_data.tsv')

    # sort df by classified pro/syn ratio 
    df = df.sort_values(by=['ProSynRatio_mean'], ascending=False)

    # plotting 
    fig, ax = plt.subplots(figsize=(5, 3)) # (w, h)

    # obtain x and y 
    x = df['ProSynRatio_mean']
    y = df['misclassified_Pro_rate_mean']
    error_y = df['misclassified_Pro_rate_std']
    error_x = df['ProSynRatio_std']

    # plotting 
    ax.errorbar(x, y, yerr=error_y, xerr=error_x, fmt='-o')

    # lines
    ax.axhline(y=0.1, color='grey', linestyle='--', linewidth=1, alpha=0.5)
    ax.axvline(x=0.25, color='grey', linestyle='--', linewidth=1, alpha=0.5)

    # plt.xticks(rotation=90)
    ax.yaxis.set_major_locator(MultipleLocator(0.1))

    # titles
    ax.set_title("Pro:Syn Ratios vs. \nProchlorococcus Misclassification Rates")
    ax.set_xlabel("Prochlorococcus:Synechococcus \nRatio", fontsize=10)        
    ax.set_ylabel("Prochlorococcus \nMisclassification Rate", fontsize=10)

    plt.tight_layout()  

    plt.savefig('data/prosyn_ratio.png')
    plt.savefig(f'data/prosyn_ratio.svg', format='svg', transparent=True)


main()