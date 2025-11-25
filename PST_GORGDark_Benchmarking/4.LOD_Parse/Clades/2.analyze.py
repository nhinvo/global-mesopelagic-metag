import pandas as pd 

def main():
    df = pd.read_table('data/parsed_kaiju_name.tsv')

    # obtain percent of reads true pos 
    df['pcnt_true_positive'] = (df['true_positive'] / df['total']) * 100 

    # average across subsets 
    df = df.groupby(['sample', 'clade'])['pcnt_true_positive'].agg(['mean', 'std']).reset_index()

    df['percent_misclassified_mean'] = 100 - df['mean']

    df = df.rename(columns={
        'mean': 'percent_correctly_classified_mean', 
        'std': 'percent_correctly_classified_std', 
    })

    df.to_csv('data/avg_true_pos.tsv', sep='\t', index=False)
    df.to_excel('data/avg_true_pos.xlsx', index=False)

if __name__ == "__main__":
    main()