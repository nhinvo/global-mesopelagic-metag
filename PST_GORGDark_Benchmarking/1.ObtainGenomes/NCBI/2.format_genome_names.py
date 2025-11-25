"""
Purpose: change genome fasta file names to standardize across 
all different databases. 
"""
from pathlib import Path
import shutil 

def rename_genomes(genome_dir, renamed_genome_outdir):
    """
    """
    genome_files = list(Path(genome_dir).glob("*.fna"))
    genome_files.extend(Path(genome_dir).glob("*.fasta"))

    for genome_file in genome_files:
        genome_name = str(genome_file.stem).replace('_genomic', '')
        destination = f'{renamed_genome_outdir}/{genome_name}.fna'
        try: 
            shutil.copy(genome_file, destination)
        except shutil.Error as e:
            print(f"Error: {e}")

if __name__ == "__main__":
    genome_dir = "NCBI_genomes"
    renamed_genome_outdir = "ProSynGenomes"
    Path(renamed_genome_outdir).mkdir(parents=True, exist_ok=True)

    rename_genomes(genome_dir, renamed_genome_outdir)