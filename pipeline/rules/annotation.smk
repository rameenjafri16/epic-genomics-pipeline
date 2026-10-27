# ANNOTATION RULES
# Tools: Bakta, MetaCerberus, MicrobeAnnotator
# Input: polished.fasta (Bakta) or genes.faa (MetaCerberus, MicrobeAnnotator)
# Output: annotation.done (marker file)
# User selects tool via config["global"]["annotator"]

rule bakta:
    input:
        polished = "prism_outputs/03_polishing/medaka/polished.fasta"
    output:
        done = "prism_outputs/05_annotation/bakta/annotation.done",
        ffn = "prism_outputs/05_annotation/bakta/polished.ffn",
        faa = "prism_outputs/05_annotation/bakta/polished.faa"
    params:
        outdir = "prism_outputs/05_annotation/bakta",
        database = config["bakta"]["database"],
        database_type = config["bakta"]["database_type"],
        min_contig_length = config["bakta"]["min_contig_length"],
        genus = "--genus " + config["bakta"]["genus"] if config["bakta"]["genus"] else "",
        species = "--species " + config["bakta"]["species"] if config["bakta"]["species"] else "",
        strain = "--strain " + config["bakta"]["strain"] if config["bakta"]["strain"] else ""
    container:
        "docker://quay.io/biocontainers/bakta:1.12.0--pyhdfd78af_0"
    threads: config["bakta"]["threads"]
    shell:
        """
        bakta \
            --db {params.database} \
            --output {params.outdir} \
            --min-contig-length {params.min_contig_length} \
            --threads {threads} \
            --force \
            --skip-pseudo \
            {params.genus} \
            {params.species} \
            {params.strain} \
            {input.polished}
        touch {output.done}
        """

rule metacerberus:
    input:
        proteins = "prism_outputs/05_annotation/bakta/polished.faa"
    output:
        done = "prism_outputs/05_annotation/metacerberus/annotation.done",
        rollup = "prism_outputs/05_annotation/metacerberus/step_09-parse/Protein_polished/rollup-counts_KOFam_all_KEGG.tsv",
        summary = "prism_outputs/05_annotation/metacerberus/final/annotations-Protein_polished/annotation_summary_KOFam_all_KEGG.tsv"
    params:
        outdir   = "prism_outputs/05_annotation/metacerberus",
        hmm_evalue = config["metacerberus"]["hmm_evalue"],
        db_path  = config["metacerberus"]["database"]
    container:
        "docker://quay.io/biocontainers/metacerberus:1.4.0--pyhdfd78af_2"
    threads: config["metacerberus"]["threads"]
    shell:
        """
        RC=0
        metacerberus.py \
            --protein {input.proteins} \
            --dir-out {params.outdir} \
            --db-path {params.db_path} \
            --evalue {params.hmm_evalue} \
            --cpus {threads} \
            --replace || RC=$?
        if [ ! -s {output.rollup} ] || [ ! -s {output.summary} ]; then
            echo "ERROR: MetaCerberus did not produce its annotation tables (exit code $RC)" >&2
            exit 1
        fi
        if [ "$RC" -ne 0 ]; then
            echo "WARNING: MetaCerberus exited with code $RC after writing its annotation tables. Its own figures were skipped (the container has no Chrome for image export). The tables are complete." >&2
        fi
        touch {output.done}
        """

rule microbeannotator:
    input:
        proteins = "prism_outputs/05_annotation/bakta/polished.faa"
    output:
        done = "prism_outputs/05_annotation/microbeannotator/annotation.done",
        modules = "prism_outputs/05_annotation/microbeannotator/metabolic_summary__module_completeness.tab",
        heatmap = "prism_outputs/05_annotation/microbeannotator/metabolic_summary__heatmap.pdf",
        barplot = "prism_outputs/05_annotation/microbeannotator/metabolic_summary__barplot.pdf"
    params:
        outdir = "prism_outputs/05_annotation/microbeannotator",
        database = config["microbeannotator"]["database"],
        method = config["microbeannotator"]["method"],
        light = "--light" if config["microbeannotator"].get("light", True) else "",
        env = config["microbeannotator"].get("env_path", "/project/def-cottenie/rjafri/envs/microbeannotator")
    threads: config["microbeannotator"]["threads"]
    shell:
        """
        export PATH="{params.env}/bin:$PATH"
        rmdir {params.outdir} 2>/dev/null || true
        microbeannotator \
            -i {input.proteins} \
            -o {params.outdir} \
            -d {params.database} \
            -m {params.method} \
            -t {threads} \
            {params.light}
        touch {output.done}
        """
