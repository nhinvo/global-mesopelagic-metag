import pandas as pd 

df = pd.read_table('data/pyANI_output/ANIb_identity.tsv', index_col=0)
df = df * 100 
df.to_excel('data/pyANI_output/pyANI.xlsx')