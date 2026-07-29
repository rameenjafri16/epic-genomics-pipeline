# TAXONOMY RULES — UNDER CONSTRUCTION
# These rules are not currently included in the pipeline.
# To re-enable, include this file in the Snakefile and
# add outputs to rule all.

# ── GTDB-Tk ──────────────────────────────────────────────────
# Requires ~84GB GTDB database. Download with:
# gtdbtk download_db --db_dir /project/def-cottenie/rjafri/databases/gtdbtk
# Then update config["gtdbtk"]["database"]

rule gtdbtk:
    input:
        polished = "prism_outputs/03_polishing/medaka/polished.fasta"
    output:
        done = "prism_outputs/08_taxonomy/gtdbtk/gtdbtk.done"
    params:
        outdir = "prism_outputs/08_taxonomy/gtdbtk",
        database = config["gtdbtk"]["database"],
        min_af = config["gtdbtk"]["min_af"]
    container:
        "docker://quay.io/biocontainers/gtdbtk:2.4.0--pyhdfd78af_0"
    threads: config["gtdbtk"]["threads"]
    shell:
        """
        export GTDBTK_DATA_PATH={params.database}
        gtdbtk classify_wf \
            --genome_dir $(dirname {input.polished}) \
            --out_dir {params.outdir} \
            --extension fasta \
            --min_af {params.min_af} \
            --cpus {threads}
        touch {output.done}
        """

rule muscle:
    input:
        sixteens = "prism_outputs/05_annotation/bakta/16S.fna"
    output:
        alignment = "prism_outputs/08_taxonomy/phylogeny/alignment.fasta"
    container:
        "docker://quay.io/biocontainers/muscle:5.3--h9948957_3"
    threads: config["muscle"]["threads"]
    shell:
        """
        mkdir -p prism_outputs/08_taxonomy/phylogeny
        muscle \
            -align {input.sixteens} \
            -output {output.alignment} \
            -threads {threads}
        """

rule fasttree2:
    input:
        alignment = "prism_outputs/08_taxonomy/phylogeny/alignment.fasta"
    output:
        tree = "prism_outputs/08_taxonomy/phylogeny/tree.nwk"
    params:
        model_flag = "-gtr" if config["fasttree2"]["model"] == "GTR" else "-jtt",
        gamma_flag = "-gamma" if config["fasttree2"]["gamma"] else ""
    container:
        "docker://quay.io/biocontainers/fasttree:2.2.0--h7b50bb2_1"
    shell:
        """
        FastTree \
            {params.model_flag} \
            {params.gamma_flag} \
            {input.alignment} > {output.tree}
        """
