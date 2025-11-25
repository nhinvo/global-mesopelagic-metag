rule cov_blast_reads:
    input:
        fwd_pro_reads = scratch_dict["pro_fasta"] / "{sample}_fwd.fasta", 
        diamond_db = Path(config["input"]["diamond_file"]),
    output:
        diamond_out = scratch_dict["coverage_analysis"]["diamond_blast"] / "{sample}.tsv",
    conda:
        "../envs/diamond-blast.yaml"
    priority: 6
    shell:
        """
        diamond blastx \
            --query {input.fwd_pro_reads} \
            --db {input.diamond_db} \
            --out {output.diamond_out} \
            --threads {resources.cpus_per_task} \
            --outfmt 6 qseqid sseqid pident nident length qstart qend sstart send evalue bitscore \
            --max-target-seqs 1
        """

rule cov_parse_blast:
    """
    Parse Diamond blast output to obtain top hit and average SCCG count. 
    """
    input:
        # read files 
        diamond_out = scratch_dict["coverage_analysis"]["diamond_blast"] / "{sample}.tsv",
        kaiju_name_pro = scratch_dict["classification"]["kaiju_name_pro"] / "{sample}_names.out",

        # cycog files 
        all_cycog_file = config["input"]["all_cycog_file"], 
        sccg_file = config["input"]["sccg_file"], 
    output:
        parsed_blast = scratch_dict["coverage_analysis"]["parsed_blast"] / "{sample}.tsv",
        coverage_output = scratch_dict["coverage_analysis"]["normalized_coverage"] / "{sample}.tsv",
    conda:
        "../envs/python.yaml"
    priority: 7
    script:
        "../scripts/3a.coverage_analysis.py"


rule cov_aggregate_parsed:
    """
    Combine parsed average normalized coverage counts. 
    """
    input:
        parsed_coverage_outputs = expand(scratch_dict["coverage_analysis"]["normalized_coverage"] / "{sample}.tsv", sample=SAMPLES), 
        samples_tsv = config["input"]["sample table"], 
    output:
        normalized_coverage = results_dict["normalized_coverage"], 
        normalized_coverage_filtered = results_dict["normalized_coverage_filtered"], 
        failed_sites = results_dict["failed_sites"], 
    params:
        coverage_threshold = config["coverage_analysis"]["coverage_threshold"], 
    conda:
        "../envs/python.yaml"
    priority: 8
    script:
        "../scripts/3b.filter_coverage.py"


