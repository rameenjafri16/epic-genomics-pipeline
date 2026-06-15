# QUAST QC RULE
# Tool: QUAST
# Input: assembly.fasta
# Output: QC report

rule quast:
    input:
        assembly = "runs/{sample}/01_assembly/{assembler}/assembly.fasta".format(
            sample="{sample}",
            assembler=config["global"]["assembler"]
        )
    output:
        report = "runs/{sample}/02_quast/report.html"
    params:
        outdir = "runs/{sample}/02_quast",
        min_contig = config["quast"]["min_contig"]
    conda:
        "../envs/quast.yaml"
    threads: config["quast"]["threads"]
    shell:
        """
        quast.py \
            {input.assembly} \
            --output-dir {params.outdir} \
            --min-contig {params.min_contig} \
            --threads {threads}
	"""
