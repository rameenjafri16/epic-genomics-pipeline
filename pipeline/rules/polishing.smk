# ============================================================
# POLISHING RULE
# Tool: Medaka
# ============================================================

rule medaka_polish:
    input:
        assembly = "runs/{sample}/01_assembly/{assembler}/assembly.fasta".format(
            sample="{sample}",
            assembler=config["global"]["assembler"]
        ),
        reads = "runs/{sample}/input/reads.fastq.gz"
    output:
        polished = "runs/{sample}/03_polishing/medaka/polished.fasta"
    params:
        outdir = "runs/{sample}/03_polishing/medaka",
        model = config["medaka"]["model"]
    container:
        "docker://quay.io/biocontainers/medaka:2.2.2--py312h3050eb1_0"
    threads: config["medaka"]["threads"]
    shell:
        """
        medaka_consensus \
            -i {input.reads} \
            -d {input.assembly} \
            -o {params.outdir} \
            -m {params.model} \
            -t {threads}
        cp {params.outdir}/consensus.fasta {output.polished}
        """
