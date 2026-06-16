# ANNOTATION RULES
# Tools: Bakta, MetaCerberus, MicrobeAnnotator
# Input: polished.fasta (Bakta) or genes.faa (MetaCerberus, MicrobeAnnotator)
# Output: annotation.done (marker file)
# User selects tool via config["global"]["annotator"]

rule bakta:
    input:
        polished = "runs/{sample}/03_polishing/medaka/polished.fasta"
    output:
        done = "runs/{sample}/05_annotation/bakta/annotation.done"
    params:
        outdir = "runs/{sample}/05_annotation/bakta",
        database = config["bakta"]["database"],
        database_type = config["bakta"]["database_type"],
        min_contig_length = config["bakta"]["min_contig_length"],
        genus = "--genus " + config["bakta"]["genus"] if config["bakta"]["genus"] else "",
        species = "--species " + config["bakta"]["species"] if config["bakta"]["species"] else "",
        strain = "--strain " + config["bakta"]["strain"] if config["bakta"]["strain"] else ""
#    conda:
#        "../envs/bakta.yaml"
# TODO: replace with bakta.yaml when ARM conda compatibility is resolved
    conda:
        "bakta_env"
    threads: config["bakta"]["threads"]
    shell:
        """
        bakta \
            --db {params.database} \
            --output {params.outdir} \
            --min-contig-length {params.min_contig_length} \
            --threads {threads} \
            --force \
            {params.genus} \
            {params.species} \
            {params.strain} \
            {input.polished}
        touch {output.done}
        """

rule metacerberus:
    input:
        proteins = "runs/{sample}/04_gene_prediction/pyrodigal/genes.faa"
    output:
        done = "runs/{sample}/05_annotation/metacerberus/annotation.done"
    params:
        outdir = "runs/{sample}/05_annotation/metacerberus",
        database = config["metacerberus"]["database"],
        hmm_evalue = config["metacerberus"]["hmm_evalue"]
    conda:
        "../envs/metacerberus.yaml"
    threads: config["metacerberus"]["threads"]
    shell:
        """
        metacerberus.py \
            --prodigal {input.proteins} \
            --dir_out {params.outdir} \
            --hmm_evalue {params.hmm_evalue} \
            --cpus {threads}
        touch {output.done}
        """

rule microbeannotator:
    input:
        proteins = "runs/{sample}/04_gene_prediction/pyrodigal/genes.faa"
    output:
        done = "runs/{sample}/05_annotation/microbeannotator/annotation.done"
    params:
        outdir = "runs/{sample}/05_annotation/microbeannotator",
        database = config["microbeannotator"]["database"],
        method = config["microbeannotator"]["method"]
    conda:
        "../envs/microbeannotator.yaml"
    threads: config["microbeannotator"]["threads"]
    shell:
        """
        microbeannotator \
            -i {input.proteins} \
            -d {params.database} \
            -o {params.outdir} \
            -m {params.method} \
            -p {threads}
        touch {output.done}
        """
