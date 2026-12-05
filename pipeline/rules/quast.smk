# ============================================================
# QUAST QC RULE
# Tool: QUAST
# ============================================================

rule quast:
    input:
        assembly = "prism_outputs/03_polishing/medaka/polished.fasta"
    output:
        report = "prism_outputs/02_quast/report.html"
    params:
        outdir = "prism_outputs/02_quast",
        min_contig = config["quast"]["min_contig"]
    container:
        "docker://quay.io/biocontainers/quast:5.3.0--py313pl5321h5ca1c30_2"
    threads: config["quast"]["threads"]
    shell:
        """
        quast.py \
            {input.assembly} \
            --output-dir {params.outdir} \
            --min-contig {params.min_contig} \
            --threads {threads}
        """
