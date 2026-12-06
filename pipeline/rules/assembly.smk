# ============================================================
# ASSEMBLY RULES
# Tools: Flye, Autocycler (with Flye, Raven, Miniasm, Canu)
# ============================================================

rule flye_assembly:
    input:
        reads = get_assembly_reads
    output:
        assembly = "prism_outputs/01_assembly/flye/assembly.fasta"
    params:
        outdir = "prism_outputs/01_assembly/flye",
        genome_size = config["flye"]["genome_size"],
        read_flag = READ_TYPE_FLAGS[config["flye"]["read_type"]],
        iterations = config["flye"]["iterations"],
        meta_flag = "--meta" if config["flye"]["meta"] else "",
        haplotypes_flag = "--keep-haplotypes" if config["flye"]["keep_haplotypes"] else "",
        min_overlap_flag = "--min-overlap " + str(config["flye"]["min_overlap"]) if config["flye"]["min_overlap"] != -1 else "",
        asm_coverage_flag = "--asm-coverage " + str(config["flye"].get("asm_coverage", -1)) if config["flye"].get("asm_coverage", -1) != -1 else ""
    container:
        "docker://quay.io/biocontainers/flye:2.9.6--py311h93bbee8_1"
    threads: config["flye"]["threads"]
    shell:
        """
        flye \
            {params.read_flag} {input.reads} \
            --out-dir {params.outdir} \
            --genome-size {params.genome_size} \
            {params.min_overlap_flag} \
            {params.asm_coverage_flag} \
            --iterations {params.iterations} \
            --threads {threads} \
            {params.meta_flag} \
            {params.haplotypes_flag}
        """

rule autocycler_assembly:
    input:
        reads = get_assembly_reads
    output:
        assembly = "prism_outputs/01_assembly/autocycler/assembly.fasta"
    params:
        outdir = "prism_outputs/01_assembly/autocycler",
        genome_size = config["flye"]["genome_size"],
        read_type = "ont_r10" if config["flye"]["read_type"] == "hq" else "ont_r9",
        use_canu = config["autocycler"].get("use_canu", False)
    container:
        "docker://quay.io/biocontainers/autocycler:0.6.2--h79ce301_0"
    threads: config["autocycler"]["threads"]
    shell:
        """
        mkdir -p {params.outdir}/assemblies

        autocycler subsample \
            --reads {input.reads} \
            --out_dir {params.outdir}/subsampled \
            --genome_size {params.genome_size}

        for reads in {params.outdir}/subsampled/*.fastq; do
            prefix=$(basename $reads .fastq)
            autocycler helper flye \
                --reads $reads \
                --out_prefix {params.outdir}/assemblies/${{prefix}}_flye \
                --genome_size {params.genome_size} \
                --read_type {params.read_type} \
                --threads {threads}
            autocycler helper raven \
                --reads $reads \
                --out_prefix {params.outdir}/assemblies/${{prefix}}_raven \
                --threads {threads}
            autocycler helper miniasm \
                --reads $reads \
                --out_prefix {params.outdir}/assemblies/${{prefix}}_miniasm \
                --threads {threads}
            if [ "{params.use_canu}" = "True" ]; then
                autocycler helper canu \
                    --reads $reads \
                    --out_prefix {params.outdir}/assemblies/${{prefix}}_canu \
                    --genome_size {params.genome_size} \
                    --read_type {params.read_type} \
                    --threads {threads}
            fi
        done

        autocycler compress \
            --reads {input.reads} \
            --assemblies {params.outdir}/assemblies/*.fasta \
            --out_dir {params.outdir}/autocycler_out

        autocycler cluster \
            --in_gfa {params.outdir}/autocycler_out/unitig_graph.gfa \
            --out_dir {params.outdir}/autocycler_out

        for gfa in {params.outdir}/autocycler_out/clusters/cluster_*/1_untrimmed.gfa; do
            cluster_dir=$(dirname $gfa)
            autocycler trim --gfa $gfa
            autocycler resolve --in_gfa $cluster_dir/2_trimmed.gfa
        done

        autocycler combine \
            --in_gfa {params.outdir}/autocycler_out/unitig_graph.gfa \
            --resolved_gfas {params.outdir}/autocycler_out/clusters/cluster_*/5_final.gfa \
            --out_gfa {params.outdir}/autocycler_out/assembly.gfa

        autocycler gfa2fasta \
            --gfa {params.outdir}/autocycler_out/assembly.gfa \
            --out_fasta {output.assembly}
        """
