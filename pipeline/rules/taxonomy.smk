# TAXONOMY AND PHYLOGENY RULES
# Tools: vsearch, FastANI, GTDB-Tk, MUSCLE, FastTree2

rule extract_16S:
    input:
        ffn  = "runs/{sample}/05_annotation/bakta/polished.ffn",
        done = "runs/{sample}/05_annotation/bakta/annotation.done"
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

rule vsearch_16S:
    input:
        sixteens = "runs/{sample}/05_annotation/bakta/16S.fna"
    output:
        hits = "runs/{sample}/08_taxonomy/vsearch/taxonomy_hit.tsv",
        refs = "runs/{sample}/08_taxonomy/vsearch/silva_matched.fasta"
    params:
        db       = config["taxonomy"]["vsearch_db"],
        identity = 0.97
    container:
        "docker://quay.io/biocontainers/vsearch:2.31.0--hd2be7a0_0"
    shell:
        """
        mkdir -p runs/{wildcards.sample}/08_taxonomy/vsearch
        if [ ! -s {input.sixteens} ]; then
            echo "No 16S sequences found for {wildcards.sample} — skipping vsearch"
            touch {output.hits}
            touch {output.refs}
        else
            vsearch \
                --usearch_global {input.sixteens} \
                --db {params.db} \
                --blast6out {output.hits} \
                --dbmatched {output.refs} \
                --id {params.identity} \
                --maxhits 10 \
                --maxaccepts 10 \
                --notrunclabels \
                --threads 1
        fi
        """

rule download_references:
    input:
        hits = "runs/{sample}/08_taxonomy/vsearch/taxonomy_hit.tsv"
    output:
        reference_list = "runs/{sample}/08_taxonomy/references/reference_list.txt"
    params:
        outdir = "runs/{sample}/08_taxonomy/references"
    shell:
        """
        mkdir -p {params.outdir}

        if [ ! -s {input.hits} ]; then
            echo "No taxonomy hits — skipping reference download"
            touch {output.reference_list}
            exit 0
        fi

        TAXON=$(awk -F'\t' '{{split($2,a,";"); print a[6]}}' {input.hits} | \
            grep -v "UCG\|metagenome\|uncultured" | \
            head -1 | sed 's/^ //')
        if [ -z "$TAXON" ]; then
            TAXON=$(awk -F'\t' '{{split($2,a,";"); print a[5]}}' {input.hits} | \
                grep -v "UCG\|metagenome\|uncultured" | \
                head -1 | sed 's/^ //')
        fi

        if [ -z "$TAXON" ]; then
            echo "No valid taxon found — skipping reference download"
            touch {output.reference_list}
            exit 0
        fi

        echo "Downloading references for: $TAXON"
        datasets download genome taxon "$TAXON" \
            --assembly-source RefSeq \
            --assembly-level complete \
            --include genome \
            --filename {params.outdir}/references.zip || true

        if [ -f {params.outdir}/references.zip ]; then
            unzip -o {params.outdir}/references.zip -d {params.outdir}/
            find {params.outdir}/ncbi_dataset/data -name "*.fna" -type f > {output.reference_list}
        else
            touch {output.reference_list}
        fi
        """

rule fastani:
    input:
        polished       = "runs/{sample}/03_polishing/medaka/polished.fasta",
        reference_list = "runs/{sample}/08_taxonomy/references/reference_list.txt"
    output:
        ani = "runs/{sample}/08_taxonomy/fastani/ani_results.tsv"
    params:
        min_fraction = config["fastani"]["min_fraction"]
    container:
        "docker://quay.io/biocontainers/fastani:1.34--hb66fcc3_7"
    threads: config["fastani"]["threads"]
    shell:
        """
        mkdir -p runs/{wildcards.sample}/08_taxonomy/fastani

        if [ ! -s {input.reference_list} ]; then
            echo "NO_ANI_HIT: No reference genomes available" > {output.ani}
            exit 0
        fi

        FOUND=0
        FRACTION=0.85
        while [ $FOUND -eq 0 ] && (( $(echo "$FRACTION >= 0.3" | bc -l) )); do
            echo "Trying FastANI with minFraction=$FRACTION"
            fastANI \
                -q {input.polished} \
                --rl {input.reference_list} \
                -o {output.ani} \
                --minFraction $FRACTION \
                -t {threads}
            if [ -s {output.ani} ]; then
                echo "Hit found at minFraction=$FRACTION"
                FOUND=1
            else
                FRACTION=$(echo "$FRACTION - 0.05" | bc -l)
            fi
        done

        if [ $FOUND -eq 0 ]; then
            echo "NO_ANI_HIT: No reference genome found at any threshold (minimum 0.3)" > {output.ani}
        fi
        """

rule gtdbtk:
    input:
        polished = "runs/{sample}/03_polishing/medaka/polished.fasta"
    output:
        done = "runs/{sample}/08_taxonomy/gtdbtk/gtdbtk.done"
    params:
        outdir   = "runs/{sample}/08_taxonomy/gtdbtk",
        database = config["gtdbtk"]["database"],
        min_af   = config["gtdbtk"]["min_af"]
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
        sixteens = "runs/{sample}/05_annotation/bakta/16S.fna",
        refs     = "runs/{sample}/08_taxonomy/vsearch/silva_matched.fasta",
        hits     = "runs/{sample}/08_taxonomy/vsearch/taxonomy_hit.tsv"
    output:
        alignment = "runs/{sample}/08_taxonomy/phylogeny/alignment.fasta"
    params:
        script = "pipeline/scripts/combine_16S.py"
    container:
        "docker://quay.io/biocontainers/muscle:5.3--h9948957_3"
    threads: config["muscle"]["threads"]
    shell:
        """
        mkdir -p runs/{wildcards.sample}/08_taxonomy/phylogeny

        if [ ! -s {input.sixteens} ]; then
            echo "No 16S sequences — skipping alignment"
            touch {output.alignment}
            exit 0
        fi

        python3 {params.script} \
            {input.sixteens} \
            {input.refs} \
            /tmp/{wildcards.sample}_combined_16S.fasta \
            {wildcards.sample}

        muscle \
            -align /tmp/{wildcards.sample}_combined_16S.fasta \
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
    container:
        "docker://quay.io/biocontainers/fasttree:2.2.0--h7b50bb2_1"
    shell:
        """
        if [ ! -s {input.alignment} ]; then
            echo "No alignment — skipping tree"
            touch {output.tree}
        else
            FastTree \
                {params.model_flag} \
                {params.gamma_flag} \
                {input.alignment} > {output.tree}
        fi
        """

rule taxonomy_done:
    input:
        fastani = "runs/{sample}/08_taxonomy/fastani/ani_results.tsv" if config["global"]["taxonomy_tool"] in ["fastani", "both"] else [],
        gtdbtk  = "runs/{sample}/08_taxonomy/gtdbtk/gtdbtk.done" if config["global"]["taxonomy_tool"] in ["gtdbtk", "both"] else [],
        tree    = "runs/{sample}/08_taxonomy/phylogeny/tree.nwk"
    output:
        done = "runs/{sample}/08_taxonomy/taxonomy.done"
    shell:
        "touch {output.done}"
