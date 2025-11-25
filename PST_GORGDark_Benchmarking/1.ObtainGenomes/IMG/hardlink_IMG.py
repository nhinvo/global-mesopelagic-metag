import os 
import pandas as pd 
from pathlib import Path 
import shutil 

df = pd.read_excel('GorgAMZ_classification.xlsx', sheet_name='Pro_syn_virus_key')
genome_list = df['Genome'].values.tolist()

genome_outdir = Path('ProSynGenomes')
genome_outdir.mkdir(parents=True, exist_ok=True)

# img_dir = '/nfs/chisholmlab001/chisholmlab/genomic_resources/strains/pro_syn_img'  # old dir path 
img_dir = "/orcd/data/chisholm/002/eofe-data008/chisholmlab/genomic_resources/strains/pro_syn_img"

for genome_name in genome_list:
    # copy IMG genomes 
    for fna_file in Path(img_dir).glob(f'{genome_name}_IMG_*/*.fna'):
        fname = fna_file.stem
        
        # skip genes or intergenic fasta files 
        if '.genes.' in fname or '.intergenic.' in fname:
            continue

        destination = f"{genome_outdir}/{genome_name}.fna"  # use edited name 
        
        # shutil.copy(fna_file, destination)  # copy file 
        
        try: 
            os.link(fna_file, destination)
        except: 
            continue
