rule rule_name:
    input:
        # files this rule needs to run
        reads = "path/to/{sample}/reads.fastq.gz"
    output:
        # files this rule will produce
        assembly = "path/to/{sample}/assembly.fasta"
    params:
        # extra values needed in the command that aren't files
        genome_size = config["flye"]["genome_size"]
    conda:
        # which conda environment to activate
        "../envs/flye.yaml"
    threads:
        # how many CPU threads this rule needs
        config["flye"]["threads"]
    shell:
        # the actual command to run
        """
        flye \
            --nano-hq {input.reads} \
            --genome-size {params.genome_size} \
            --threads {threads} \
            --out-dir {output.assembly}
        """
