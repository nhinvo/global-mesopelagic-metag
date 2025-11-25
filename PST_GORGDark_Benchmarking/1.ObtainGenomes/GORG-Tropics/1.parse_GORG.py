"""
Purpose: to separate GORG fasta file into multiple genome files. 

01/30/24
"""
import pandas as pd 
from Bio import SeqIO
from pathlib import Path 

INPUT_GORG_FASTA = 'data/GORG_dl/GORG_v1.fasta'  # fasta file with all GORG genomes 

def genome_list(info_dir):
    """
    Return a list of names for genomes in classification DB. 
    """
    hets_genomes = pd.read_csv(f'{info_dir}/GORG-Tropics_heterotroph_genomes.txt', names=['Genome'])
    hets_genomes = hets_genomes['Genome'].values.tolist()

    prosyn_genomes = pd.read_excel(f'{info_dir}/GorgAMZ_classification.xlsx', sheet_name='Pro_syn_virus_key')
    prosyn_genomes = prosyn_genomes[prosyn_genomes['Group'] !='Virus']
    prosyn_genomes = prosyn_genomes['Genome'].values.tolist()
    
    GORG_genome_names = hets_genomes + prosyn_genomes

    return GORG_genome_names

if __name__ == "__main__":
    outdir = 'genomes'
    Path(outdir).mkdir(parents=True, exist_ok=True)

    # obtain list of genomes to save 
    info_dir = "data/classification_db_info"
    genome_list = genome_list(info_dir)

    prev_genome_name = ''  # for keeping track of genome name 

    with open(INPUT_GORG_FASTA, 'r') as input_GORG_file:
        lines_to_write = []

        # process each line in file 
        for line in input_GORG_file:
            line = line.strip()

            if line.startswith('>'):
                # obtain genome name from header 
                genome_name = line.split('_')[0].replace('>', '')

                # when loop gets to another genome: 
                if (genome_name != prev_genome_name) & (prev_genome_name != '') & (genome_name in genome_list):
                    # new genome = save previous genome into file 
                    with open(f'{outdir}/{prev_genome_name}.fasta', 'w') as output_fasta:
                        output_fasta.write('\n'.join(lines_to_write))
                    
                    # reset list 
                    lines_to_write = []

                    # append new header line
                    lines_to_write.append(line)

                else:
                    # append header line to current genome list 
                    lines_to_write.append(line)

                prev_genome_name = genome_name 
            
            # not header, sequence line 
            else:
                # add sequence line to list
                lines_to_write.append(line)
                