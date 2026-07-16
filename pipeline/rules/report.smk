# MULTIQC REPORT RULE
# Tool: MultiQC
# Input: outputs from all pipeline steps
# Output: multiqc_report.html — comprehensive run summary

rule multiqc:
    input:
        quast = expand("runs/{sample}/02_quast/report.html", sample=SAMPLES),
        busco = expand("runs/{sample}/06_qc/busco/busco.done", sample=SAMPLES),
        checkm2 = expand("runs/{sample}/06_qc/checkm2/quality_report.tsv", sample=SAMPLES),
        taxonomy = expand("runs/{sample}/08_taxonomy/taxonomy.done", sample=SAMPLES)
    output:
        report = "runs/multiqc/multiqc_report.html"
    params:
        outdir = "runs/multiqc",
        runs_dir = "runs/"
    container:
        "docker://quay.io/biocontainers/multiqc:1.35--pyhdfd78af_1"
    shell:
        """
        multiqc \
            {params.runs_dir} \
            --outdir {params.outdir} \
            --force
        """
