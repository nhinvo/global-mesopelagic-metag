rule pro_kaiju_name_extract:
    input:
        kaiju_name = scratch_dict["classified_kaiju_read_output"] / "{sample}_names.out",      
    output:
        # extract rows classifed as pro: [read_name, classification]
        kaiju_name_pro = scratch_dict["classification"]["kaiju_name_pro"] / "{sample}_names.out",
        
        # extract rows classifed as pro: [read_name]
        pro_read_name = scratch_dict["classification"]["pro_read_name"] / "{sample}.txt", 
    priority: 4
    shell:
        """
        grep -i "Prochlorococcus" {input.kaiju_name} \
            | grep -Evi "phage|virus" \
            | cut -f2,4 > {output.kaiju_name_pro}

        grep -i "Prochlorococcus" {input.kaiju_name} \
            | grep -Evi "phage|virus" \
            | cut -f2 > {output.pro_read_name}
        """
        
rule cov_parse_blast:
    """
    Parse Diamond blast output to obtain top hit and average SCCG count. 
    """
    input:
        # read files 
        diamond_out = scratch_dict["diamond_blast"] / "{sample}.tsv",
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
    conda:
        "../envs/python.yaml"
    priority: 8
    script:
        "../scripts/3b.agg_coverage.py"


