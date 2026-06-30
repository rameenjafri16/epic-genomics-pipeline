# TAXONOMY AND PHYLOGENY RULES
# Tools: FastANI, GTDB-Tk, MUSCLE, FastTree2
# Input: polished.fasta
# Output: taxonomy.done (marker file)
# User selects FastANI, GTDB-Tk, or both via config

rule fastani:
    input:
        polished = "runs/{sample}/03_polishing/medaka/polished.fasta"
    output:
        ani = "runs/{sample}/08_taxonomy/fastani/ani_results.tsv"
    params:
        reference_list = config["fastani"]["reference_list"],
        min_fraction = config["fastani"]["min_fraction"]
    conda:
        "../envs/fastani.yaml"
    threads: config["fastani"]["threads"]
    shell:
        """
        fastANI \
            -q {input.polished} \
            --rl {params.reference_list} \
            -o {output.ani} \
            --minFraction {params.min_fraction} \
            -t {threads}
        """

rule gtdbtk:
    input:
        polished = "runs/{sample}/03_polishing/medaka/polished.fasta"
    output:
        done = "runs/{sample}/08_taxonomy/gtdbtk/gtdbtk.done"
    params:
        outdir = "runs/{sample}/08_taxonomy/gtdbtk",
        database = config["gtdbtk"]["database"],
        min_af = config["gtdbtk"]["min_af"]
    conda:
        "../envs/gtdbtk.yaml"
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
rule extract_16S:
    input:
        ffn = "runs/{sample}/05_annotation/bakta/polished.ffn"
    output:
        sixteens = "runs/{sample}/05_annotation/bakta/16S.fna"
    run:
        from Bio import SeqIO
        records = []
        for rec in SeqIO.parse(input.ffn, "fasta"):
            if "16S ribosomal RNA" in rec.description:
                records.append(rec)
        SeqIO.write(records, output.sixteens, "fasta")
        print(f"Extracted {len(records)} 16S sequences")

rule muscle:
    input:
        sixteens = "runs/{sample}/05_annotation/bakta/16S.fna"
    output:
        alignment = "runs/{sample}/08_taxonomy/phylogeny/alignment.fasta"
    conda:
        "../envs/phylogeny.yaml"
    threads: config["muscle"]["threads"]
    shell:
        """
        muscle \
            -align {input.sixteens} \
            -output {output.alignment} \
            -threads {threads}
        """

rule fasttree2:
    input:
        alignment = "runs/{sample}/08_taxonomy/phylogeny/alignment.fasta"
    output:
        tree = "runs/{sample}/08_taxonomy/phylogeny/tree.nwk"
    params:
        model_flag = "-gtr" if config["fasttree2"]["model"] == "GTR" else "-jtt",
        gamma_flag = "-gamma" if config["fasttree2"]["gamma"] else ""
    conda:
        "../envs/phylogeny.yaml"
    shell:
        """
        FastTree \
            {params.model_flag} \
            {params.gamma_flag} \
            {input.alignment} > {output.tree}
        """

rule taxonomy_done:
    input:
        fastani = "runs/{sample}/08_taxonomy/fastani/ani_results.tsv" if config["global"]["taxonomy_tool"] in ["fastani", "both"] else [],
        gtdbtk = "runs/{sample}/08_taxonomy/gtdbtk/gtdbtk.done" if config["global"]["taxonomy_tool"] in ["gtdbtk", "both"] else [],
        tree = "runs/{sample}/08_taxonomy/phylogeny/tree.nwk"
    output:
        done = "runs/{sample}/08_taxonomy/taxonomy.done"
    shell:
        "touch {output.done}"
