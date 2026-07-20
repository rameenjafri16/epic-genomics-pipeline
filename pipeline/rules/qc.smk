# ============================================================
# QUALITY ASSESSMENT RULES
# Tools: CheckM2, BUSCO
# ============================================================

rule checkm2:
    input:
        polished = "runs/{sample}/03_polishing/medaka/polished.fasta"
    output:
        report = "runs/{sample}/06_qc/checkm2/quality_report.tsv"
    params:
        outdir = "runs/{sample}/06_qc/checkm2",
        database = config["checkm2"]["database"]
    container:
        "docker://quay.io/biocontainers/checkm2:1.1.0--pyh7e72e81_1"
    threads: config["checkm2"]["threads"]
    shell:
        """
        checkm2 predict \
            --input {input.polished} \
            --output-directory {params.outdir} \
            --database_path {params.database} \
            --threads {threads} \
            --force
        """

rule busco:
    input:
        polished = "runs/{sample}/03_polishing/medaka/polished.fasta"
    output:
        done = "runs/{sample}/06_qc/busco/busco.done"
    params:
        outdir = "runs/{sample}/06_qc/busco",
        lineage = config["busco"]["lineage"],
        mode = config["busco"]["mode"],
        download_path = "/project/def-cottenie/rjafri/databases/busco"
    container:
        "docker://quay.io/biocontainers/busco:5.8.3--pyhdfd78af_0"
    threads: config["busco"]["threads"]
    shell:
        """
        busco \
            -i {input.polished} \
            -o {params.outdir} \
            -l {params.lineage} \
            -m {params.mode} \
            -c {threads} \
            --download_path {params.download_path} \
            --offline \
            --force
        touch {output.done}
        """
