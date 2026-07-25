# ANNOTATION RULES
# Tools: Bakta, MetaCerberus, MicrobeAnnotator
# Input: polished.fasta (Bakta) or genes.faa (MetaCerberus, MicrobeAnnotator)
# Output: annotation.done (marker file)
# User selects tool via config["global"]["annotator"]

rule bakta:
    input:
        polished = "runs/{sample}/03_polishing/medaka/polished.fasta"
    output:
        done = "runs/{sample}/05_annotation/bakta/annotation.done",
        ffn = "runs/{sample}/05_annotation/bakta/polished.ffn"
    params:
        outdir = "runs/{sample}/05_annotation/bakta",
        database = config["bakta"]["database"],
        database_type = config["bakta"]["database_type"],
        min_contig_length = config["bakta"]["min_contig_length"],
        genus = "--genus " + config["bakta"]["genus"] if config["bakta"]["genus"] else "",
        species = "--species " + config["bakta"]["species"] if config["bakta"]["species"] else "",
        strain = "--strain " + config["bakta"]["strain"] if config["bakta"]["strain"] else ""
    container:
        "docker://quay.io/biocontainers/bakta:1.12.0--pyhdfd78af_0"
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
        hmm_evalue = config["metacerberus"]["hmm_evalue"]
        db_path  = config["metacerberus"]["database"]
    container:
        "docker://quay.io/biocontainers/metacerberus:1.4.0--pyhdfd78af_2"
    threads: config["metacerberus"]["threads"]
    shell:
        """
shell:
        """
        metacerberus.py \
            --protein {input.proteins} \
            --nanopore \
            --dir-out {params.outdir} \
            --db-path {params.db_path} \
            --evalue {params.hmm_evalue} \
            --cpus {threads} \
            --replace
        touch {output.done}
        """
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
    container:
        "docker://quay.io/biocontainers/microbeannotator:2.0.5--pyhdfd78af_0"
    threads: config["microbeannotator"]["threads"]
    shell:
        """
        microbeannotator \
            -i {input.proteins} \
            -o {params.outdir} \
            -d {params.database} \
            -m {params.method} \
            -t {threads} \
            --light
        touch {output.done}
        """
