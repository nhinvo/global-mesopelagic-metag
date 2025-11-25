"""
"""
import pandas as pd 
from pathlib import Path 

READ_DIR = "/orcd/data/chisholm/002/hstor001/nvo/projects/25_PST_GORGDark_Benchmarking/3.LOD_Benchmark/6-ProHetsRatio/2.ReadSim/data/2.ReadSim/3.concat_simulated"
FMI_PATH_PREFIX = "/orcd/data/chisholm/002/hstor001/nvo/projects/25_PST_GORGDark_Benchmarking/3.LOD_Benchmark/6-ProHetsRatio/1.GenomeSubset/data/2.KaijuFmiSubset/subsetted_ProSynTax_GORG_dark_"

def main():
    data = {}
    for fpath in Path(READ_DIR).glob('*'):
        sname = fpath.stem[:-2]  # sample name without read type (e.g. remove the '_1' or '_2')

        read_type = fpath.stem[-1]  # read type (i.e. 1 or 2)
        read_type = 'forward read' if read_type == '1' else 'reverse read'

        if sname not in data.keys():
            data[sname] = {}

        data[sname][read_type] = str(fpath)

    df = pd.DataFrame.from_dict(data, orient='index').reset_index()
    df.columns = ['sample', 'forward read', 'reverse read']    

    # obtain subset number 
    df['subset_num'] = df['sample'].str.split('_').str[1]  # fname: subset_{num}_{sname}_{readtype}.fastq
    
    # obtain unique fmi path 
    df['fmi path'] = FMI_PATH_PREFIX + df['subset_num'] + '.fmi'  # e.g. subsetted_ProSynTax_GORG_dark_9.fmi

    df.to_csv('samples.tsv', sep='\t', index=False)

main()