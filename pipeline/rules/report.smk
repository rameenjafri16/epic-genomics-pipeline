# MULTIQC REPORT RULE
# Tool: MultiQC
# Input: outputs from all pipeline steps
# Output: multiqc_report.html — comprehensive run summary

rule multiqc:
    input:
        quast = expand("prism_outputs/02_quast/report.html", sample=SAMPLES),
        busco = expand("prism_outputs/06_qc/busco/busco.done", sample=SAMPLES),
        checkm2 = expand("prism_outputs/06_qc/checkm2/quality_report.tsv", sample=SAMPLES),
        taxonomy = expand("prism_outputs/08_taxonomy/taxonomy.done", sample=SAMPLES)
    output:
        report = "prism_outputs/multiqc/multiqc_report.html"
    params:
        outdir = "prism_outputs/multiqc",
        runs_dir = "./"
    container:
        "docker://quay.io/biocontainers/multiqc:1.35--pyhdfd78af_1"
    shell:
        """
        multiqc \
            {params.runs_dir} \
            --outdir {params.outdir} \
            --force
        """

rule generate_report:
    input:
        multiqc = "prism_outputs/multiqc/multiqc_report.html",
        checkm2 = "prism_outputs/06_qc/checkm2/quality_report.tsv",
        taxonomy = "prism_outputs/08_taxonomy/taxonomy.done",
        orthofinder = "prism_outputs/07_novel_genes/orthofinder/orthofinder.done",
        interproscan = "prism_outputs/05_annotation/interproscan/interproscan.done" if config["global"]["run_interproscan"] else [],
        metacerberus = "prism_outputs/05_annotation/metacerberus/annotation.done" if config["global"].get("run_metacerberus", False) else [],
        microbeannotator = "prism_outputs/05_annotation/microbeannotator/annotation.done" if config["global"].get("run_microbeannotator", False) else []
    output:
        report = "html/report.html"
    params:
        script = os.path.join(workflow.basedir, "..", "pipeline/scripts/generate_isolate_report.py")
    shell:
        """
        mkdir -p html
        python3 {params.script} \
            --output {output.report}
        """
