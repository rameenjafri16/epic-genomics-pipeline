# ============================================================
# POLISHING RULE
# Tool: Medaka
# ============================================================

rule medaka_polish:
    input:
        assembly = "prism_outputs/01_assembly/{assembler}/assembly.fasta".format(
            sample="{sample}",
            assembler=config["global"]["assembler"]
        ),
        reads = "input/seqs.fastq.gz"
    output:
        polished = "prism_outputs/03_polishing/medaka/polished.fasta"
    params:
        outdir = "prism_outputs/03_polishing/medaka",
        model = config["medaka"]["model"]
    container:
        "docker://quay.io/biocontainers/medaka:2.2.2--py312h3050eb1_0"
    threads: config["medaka"]["threads"]
    shell:
        """
        export MEDAKA_DATAPATH=/project/def-cottenie/rjafri/databases/medaka_models
        medaka_consensus \
            -i {input.reads} \
            -d {input.assembly} \
            -o {params.outdir} \
            -m {params.model} \
            -t {threads}
        cp {params.outdir}/consensus.fasta {output.polished}
        """
