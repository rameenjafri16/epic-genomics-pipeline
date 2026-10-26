# TAXONOMY AND PHYLOGENY RULES
# Tools: vsearch, FastANI, GTDB-Tk, MUSCLE, FastTree2
# Input: polished.fasta
# Output: taxonomy.done (marker file)
# User selects FastANI, GTDB-Tk, or both via config

rule vsearch_16S:
    input:
        sixteens = "prism_outputs/05_annotation/bakta/16S.fna"
    output:
        hits = "prism_outputs/08_taxonomy/vsearch/taxonomy_hit.tsv"
    params:
        db = config["taxonomy"]["vsearch_db"],
        identity = 0.97
    container:
        "docker://quay.io/biocontainers/vsearch:2.31.0--hd2be7a0_0"
    shell:
        """
        mkdir -p prism_outputs/08_taxonomy/vsearch
        vsearch \
            --usearch_global {input.sixteens} \
            --db {params.db} \
            --blast6out {output.hits} \
            --id {params.identity} \
            --maxhits 1 \
            --notrunclabels \
            --threads 1
        """

rule download_references:
    input:
        hits = "prism_outputs/08_taxonomy/vsearch/taxonomy_hit.tsv"
    output:
        reference_list = "prism_outputs/08_taxonomy/references/reference_list.txt"
    params:
        outdir = "prism_outputs/08_taxonomy/references"
    shell:
        """
        mkdir -p {params.outdir}

        TAXON=""
        for FIELD in 6 5 4; do
            CAND=$(awk -F'\t' -v f=$FIELD '{{split($2,a,";"); print a[f]}}' {input.hits} | \
                grep -v "UCG\|metagenome\|uncultured" | \
                head -1 | sed 's/^ //' || true)
            if [ -n "$CAND" ]; then TAXON="$CAND"; break; fi
        done

        echo "Downloading references for: ${{TAXON:-none}}"
        echo "${{TAXON:-none}}" > {params.outdir}/taxon_used.txt
        if [ -n "$TAXON" ]; then
            datasets download genome taxon "$TAXON" \
                --assembly-source RefSeq \
                --assembly-level complete \
                --include genome \
                --filename {params.outdir}/references.zip || true
            unzip -o {params.outdir}/references.zip -d {params.outdir}/ > /dev/null 2>&1 || true
        fi
        find {params.outdir}/ncbi_dataset/data -name "*.fna" -type f 2>/dev/null > {output.reference_list} || true
        touch {output.reference_list}
        """

rule extract_16S:
    input:
        ffn = "prism_outputs/05_annotation/bakta/polished.ffn",
        done = "prism_outputs/05_annotation/bakta/annotation.done"
    output:
        sixteens = "prism_outputs/05_annotation/bakta/16S.fna"
    run:
        from Bio import SeqIO
        records = []
        for rec in SeqIO.parse(input.ffn, "fasta"):
            if "16S ribosomal RNA" in rec.description:
                records.append(rec)
        SeqIO.write(records, output.sixteens, "fasta")
        print(f"Extracted {len(records)} 16S sequences")


rule fastani:
    input:
        polished = "prism_outputs/03_polishing/medaka/polished.fasta",
        reference_list = "prism_outputs/08_taxonomy/references/reference_list.txt"
    output:
        ani = "prism_outputs/08_taxonomy/fastani/ani_results.tsv"
    params:
        min_fraction = config["fastani"]["min_fraction"]
    container:
        "docker://quay.io/biocontainers/fastani:1.34--hb66fcc3_7"
    threads: config["fastani"]["threads"]
    shell:
        """
        mkdir -p prism_outputs/08_taxonomy/fastani

        for FRACTION in 0.85 0.80 0.75 0.70 0.65 0.60 0.55 0.50 0.45 0.40 0.35 0.30; do
            echo "Trying FastANI with minFraction=$FRACTION"
            fastANI \
                -q {input.polished} \
                --rl {input.reference_list} \
                -o {output.ani} \
                --minFraction $FRACTION \
                -t {threads}
            if [ -s {output.ani} ]; then
                echo "Hit found at minFraction=$FRACTION"
                break
            fi
        done
        if [ ! -s {output.ani} ]; then
            echo "NO_ANI_HIT: No reference genome found at any threshold" > {output.ani}
        fi
        """

rule taxonomy_done:
    input:
        fastani = "prism_outputs/08_taxonomy/fastani/ani_results.tsv" if config["global"]["taxonomy_tool"] in ["fastani", "both"] else [],
        gtdbtk = "prism_outputs/08_taxonomy/gtdbtk/gtdbtk.done" if config["global"]["taxonomy_tool"] in ["gtdbtk", "both"] else [],
    output:
        done = "prism_outputs/08_taxonomy/taxonomy.done"
    shell:
        "touch {output.done}"
