import os 
from pathlib import Path 

REFSEQ_ARCHAEAL = "/orcd/data/chisholm/002/hstor001/bioinfo/projects/25_ProSynTaxDB/ProSynTaxDB_final/genomes/archaea_refseq/nucleotide_sequences/archaea_refseq/ncbi_dataset/data"
REFSEQ_BACTERIA = "/orcd/data/chisholm/002/hstor001/bioinfo/projects/25_ProSynTaxDB/ProSynTaxDB_final/genomes/bacterial_refseq/nucleotide_sequences/bacteria_refseq/ncbi_dataset/data"

def main():
    Path('HeterotrophGenomes').mkdir(exist_ok=True)

    archael_fpaths = [fpath for fpath in Path(REFSEQ_ARCHAEAL).glob('*/*fna')]
    bacteria_fpaths = [fpath for fpath in Path(REFSEQ_BACTERIA).glob('*/*fna')]
    fpaths = archael_fpaths + bacteria_fpaths

    for fpath in fpaths:
        file_name = fpath.name

        source = fpath 
        destination = f'HeterotrophGenomes/{file_name}'

        try:
            os.link(source, destination)
        except Exception as e:
            print(f'Error harlinking file: {file_name}')
            print(e)

main()