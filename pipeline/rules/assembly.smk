rule flye_assembly:
    input:
        reads = "runs/{sample}/input/reads.fastq.gz"
    output:
        assembly = "runs/{sample}/01_assembly/flye/assembly.fasta"
    params:
        outdir = "runs/{sample}/01_assembly/flye",
        genome_size = config["flye"]["genome_size"],
        read_flag = READ_TYPE_FLAGS[config["flye"]["read_type"]],
        min_overlap = config["flye"]["min_overlap"],
        iterations = config["flye"]["iterations"],
        meta_flag = "--meta" if config["flye"]["meta"] else "",
        haplotypes_flag = "--keep-haplotypes" if config["flye"]["keep_haplotypes"] else "",
        min_overlap_flag = "--min-overlap " + str(config["flye"]["min_overlap"]) if config["flye"]["min_overlap"] != -1 else ""

    conda:
        "../envs/flye.yaml"
    threads: config["flye"]["threads"]
    shell:
        """
        flye \
            {params.read_flag} {input.reads} \
            --out-dir {params.outdir} \
            --genome-size {params.genome_size} \
            {params.min_overlap_flag} \
            --iterations {params.iterations} \
            --threads {threads} \
            {params.meta_flag} \
            {params.haplotypes_flag}
        """

rule autocycler_assembly:
    input:
        reads = "runs/{sample}/input/reads.fastq.gz"
    output:
        assembly = "runs/{sample}/01_assembly/autocycler/assembly.fasta"
    params:
        outdir = "runs/{sample}/01_assembly/autocycler",
        min_read_length = config["autocycler"]["min_read_length"],
        min_read_quality = config["autocycler"]["min_read_quality"]
    conda:
        "../envs/autocycler.yaml"
    threads: config["autocycler"]["threads"]
    shell:
        """
        autocycler \
            --reads {input.reads} \
            --out-dir {params.outdir} \
            --min-read-length {params.min_read_length} \
            --min-read-quality {params.min_read_quality} \
            --threads {threads}
        cp {params.outdir}/assembly.fasta {output.assembly}
        """
