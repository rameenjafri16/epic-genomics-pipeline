# QUALITY ASSESSMENT RULES
# Tools: BUSCO, CheckM2
# Input: polished.fasta
# Output: busco.done, quality_report.tsv
# Both tools run in parallel on the polished assembly

'''
rule busco:
    input:
        polished = "runs/{sample}/03_polishing/medaka/polished.fasta"
    output:
        done = "runs/{sample}/06_qc/busco/busco.done"
    params:
        outdir = "runs/{sample}/06_qc/busco",
        lineage = config["busco"]["lineage"],
        mode = config["busco"]["mode"]
    conda:
        "../envs/busco.yaml"
    threads: config["busco"]["threads"]
    shell:
        """
        busco \
            -i {input.polished} \
            -o {params.outdir} \
            -l {params.lineage} \
            -m {params.mode} \
            -c {threads} \
            --force
        touch {output.done}
        """
'''

rule checkm2:
    input:
        polished = "runs/{sample}/03_polishing/medaka/polished.fasta"
    output:
        report = "runs/{sample}/06_qc/checkm2/quality_report.tsv"
    params:
        outdir = "runs/{sample}/06_qc/checkm2",
        database = config["checkm2"]["database"]
    conda:
    # TODO: replace with checkm2.yaml when ARM conda compatibility is resolved
        "checkm2"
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
