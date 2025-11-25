import pandas as pd 
from pathlib import Path 

def linear_interpolation(x1, y1, x2, y2, y):
  """
  Calculates the y value for a given x using linear interpolation.

  Args:
    x1: x-coordinate of the first point.
    y1: y-coordinate of the first point.
    x2: x-coordinate of the second point.
    y2: y-coordinate of the second point.
    x: x-coordinate for which to calculate the y value.

  Returns:
    The interpolated y value.
  """
  x = x1 + ((y - y1) / (y2 - y1)) * (x2 - x1)
  return x

def obtain_x(y, df, x_col, y_col):
    """
    Obtain x1, y1, x2, y2 and calculate x at provided y. 
    """
    # obtain rows with rates > y value provided 
    greater = df[df[y_col] > y]
    greater = greater[greater[y_col] == greater[y_col].min()]

    x1 = greater.iloc[0, df.columns.get_loc(x_col)]
    y1 = greater.iloc[0, df.columns.get_loc(y_col)]

    lower = df[df[y_col] < y]
    lower = lower[lower[y_col] == lower[y_col].max()]
    x2 = lower.iloc[0, df.columns.get_loc(x_col)]
    y2 = lower.iloc[0, df.columns.get_loc(y_col)]

    x = linear_interpolation(x1, y1, x2, y2, y)
    return x

def process_data(data_dict):
    """
    """
    df = pd.read_table(data_dict['fpath'])
    col_names = [i for i in df.columns]
    
    # obtain col names 
    x_col = [i for i in col_names if ('mean' in i and 'misclassified' not in i)][0]  # abundance or ratio
    y_col = [i for i in col_names if ('mean' in i and 'misclassified' in i)][0]  # misclassification rate 

    # obtain cols of interest 
    df = df[[x_col, y_col]]

    # sort (for plotting)
    df = df.sort_values(by=[y_col], ascending=False).reset_index()


    # cycle through each value and perform linear interpolation 
    y_values = data_dict['thresholds']
    data_dict['threshold_pairs'] = []

    for y in y_values:
        x = obtain_x(y, df, x_col, y_col)

        data_dict['threshold_pairs'].append([x,y])

    # add other data to dict 
    data_dict['df'] = df
    data_dict['x_col'] = x_col
    data_dict['y_col'] = y_col

    return data_dict

def main():
    data = {
        'fpath': 'data/summary_parsed_data.tsv', 
        'thresholds': [0.05, 0.1], 
    }

    # obtain min abundance at thresholds 
    data_dict = process_data(data)

    # convert to pcnt 
    df = pd.DataFrame(data_dict['threshold_pairs'], columns=['min_abundance', 'threshold'])
    df['min_abundance'] = df['min_abundance'] * 100 

    # save data 
    df.to_excel('data/MinProAbundance.xlsx', index=False)
    df.to_csv('data/MinProAbundance.tsv', sep='\t', index=False)


if __name__ == "__main__":
    main()