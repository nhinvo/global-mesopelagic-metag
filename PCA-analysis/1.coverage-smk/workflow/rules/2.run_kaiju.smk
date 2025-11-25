rule kaiju_run:
    input:
        r1 = scratch_dict["trimmed_reads"] / "{sample}_1_trimmed.fastq.gz",
        r2 = scratch_dict["trimmed_reads"] / "{sample}_2_trimmed.fastq.gz",
        nodes = Path(config["input"]["nodes_file"]),
        fmi = Path(config["input"]["fmi_file"]),
    output:
        temp(scratch_dict["classification"]["base_kaiju"] / "{sample}_kaiju.txt"), 
    conda:
        "../envs/kaiju.yaml"
    priority: 2
    shell:
        """
        kaiju \
            -z {resources.cpus_per_task} \
            -m 11 -s 65 -E 0.05 -x \
            -e 5 -t {input.nodes} -f {input.fmi} \
            -i {input.r1} {input.r2} \
            -o {output}
        """


rule kaiju_name:
    """
    Returns [sample]_name.out file that contains cols: [classification, read_name, taxonid, full_taxa]
    
    Notes: 
        -p: print the full taxon path instead of just the taxon name.
        -u: omit unclassified reads (saves space).
    """
    input:
        kaiju = scratch_dict["classification"]["base_kaiju"] / "{sample}_kaiju.txt",
        nodes = Path(config["input"]["nodes_file"]),
        names = Path(config["input"]["names_file"]),
    output:
        temp(scratch_dict["classification"]["kaiju_name"] / "{sample}_names.out"),      
    conda:
        "../envs/kaiju.yaml"
    priority: 3
    shell:
        """
        kaiju-addTaxonNames \
            -t {input.nodes} \
            -n {input.names} \
            -i {input.kaiju} \
            -p -u -o {output}
        """


rule kaiju_name_extract:
    input:
        kaiju_name = scratch_dict["classification"]["kaiju_name"] / "{sample}_names.out",      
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

rule extract_pro_reads:
    """
    Extract reads classified as Pro into FASTA file for downstream BLAST. 
    """
    input: 
        r1 = scratch_dict["trimmed_reads"] / "{sample}_1_trimmed.fastq.gz",
        pro_read_name = scratch_dict["classification"]["pro_read_name"] / "{sample}.txt", 
    output:
        temp(scratch_dict["pro_fasta"] / "{sample}_fwd.fasta"), 
    conda:
        "../envs/seqtk.yaml"
    priority: 5
    shell:
        """
        seqtk subseq {input.r1} {input.pro_read_name} | seqtk seq -A > {output}
        """

