# NOVEL GENE DETECTION RULE
# Tool: OrthoFinder
# Input: genes.faa
# Output: orthofinder.done (marker file)

rule select_references:
    input:
        assembly = "prism_outputs/03_polishing/medaka/polished.fasta",
        reference_list = "prism_outputs/08_taxonomy/references/reference_list.txt"
    output:
        closest = "prism_outputs/07_novel_genes/orthofinder/closest_references.txt"
    params:
        n_refs = 4,
        outdir = "prism_outputs/07_novel_genes/orthofinder/mash"
    container:
        "docker://quay.io/biocontainers/mash:2.3--hf85e966_11"
    threads: 4
    shell:
        """
        mkdir -p {params.outdir}
        if [ ! -s {input.reference_list} ]; then
            echo "ERROR: no reference genomes were downloaded, so OrthoFinder has nothing to compare against" >&2
            exit 1
        fi
        mash sketch -s 10000 -p {threads} -o {params.outdir}/isolate {input.assembly}
        mash sketch -s 10000 -p {threads} -o {params.outdir}/references -l {input.reference_list}
        mash dist -p {threads} {params.outdir}/isolate.msh {params.outdir}/references.msh > {params.outdir}/distances.tsv
        sort -k3,3g {params.outdir}/distances.tsv > {params.outdir}/distances.sorted.tsv
        head -n {params.n_refs} {params.outdir}/distances.sorted.tsv | cut -f2 > {output.closest}
        echo "Closest references to this isolate:"
        cat {output.closest}
        """

rule reference_proteomes:
    input:
        closest = "prism_outputs/07_novel_genes/orthofinder/closest_references.txt"
    output:
        proteomes = directory("prism_outputs/07_novel_genes/orthofinder/reference_proteomes")
    params:
        procedure = config["pyrodigal"]["procedure"],
        translation_table = config["pyrodigal"]["translation_table"]
    container:
        "docker://quay.io/biocontainers/pyrodigal:3.7.1--py313h8c92656_1"
    shell:
        """
        mkdir -p {output.proteomes}
        while read -r FNA; do
            NAME=$(basename "$FNA" .fna)
            pyrodigal -i "$FNA" -a {output.proteomes}/$NAME.faa -o /dev/null -p {params.procedure} -g {params.translation_table}
            if [ ! -s {output.proteomes}/$NAME.faa ]; then
                echo "ERROR: no proteins predicted for $FNA" >&2
                exit 1
            fi
        done < {input.closest}
        """

rule orthofinder:
    input:
        proteins = "prism_outputs/04_gene_prediction/pyrodigal/genes.faa",
        proteomes = "prism_outputs/07_novel_genes/orthofinder/reference_proteomes"
    output:
        done = "prism_outputs/07_novel_genes/orthofinder/orthofinder.done"
    params:
        outdir = "prism_outputs/07_novel_genes/orthofinder",
        search_program = config["orthofinder"]["search_program"],
        method = config["orthofinder"]["method"],
        inflation = config["orthofinder"]["inflation"]
    container:
        "docker://quay.io/biocontainers/orthofinder:3.1.5--hdfd78af_0"
    threads: config["orthofinder"]["threads"]
    shell:
        """
        rm -rf {params.outdir}/input
        mkdir -p {params.outdir}/input
        tr -d '*' < {input.proteins} > {params.outdir}/input/isolate.faa
        for F in {input.proteomes}/*.faa; do
            tr -d '*' < "$F" > {params.outdir}/input/$(basename "$F")
        done
        N=$(ls {params.outdir}/input/*.faa | wc -l)
        if [ "$N" -lt 2 ]; then
            echo "ERROR: OrthoFinder needs at least 2 proteomes, found $N" >&2
            exit 1
        fi
        orthofinder -f {params.outdir}/input -S {params.search_program} -M {params.method} -I {params.inflation} -t {threads}
        if ! ls {params.outdir}/input/OrthoFinder/Results_*/Orthogroups/Orthogroups.tsv > /dev/null 2>&1; then
            echo "ERROR: OrthoFinder finished but produced no Orthogroups.tsv" >&2
            exit 1
        fi
        touch {output.done}
        """
