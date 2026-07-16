# NOVEL GENE DETECTION RULE
# Tool: OrthoFinder
# Input: genes.faa
# Output: orthofinder.done (marker file)

rule orthofinder:
    input:
        proteins = "runs/{sample}/04_gene_prediction/pyrodigal/genes.faa"
    output:
        done = "runs/{sample}/07_novel_genes/orthofinder/orthofinder.done"
    params:
        outdir = "runs/{sample}/07_novel_genes/orthofinder",
        search_program = config["orthofinder"]["search_program"],
        method = config["orthofinder"]["method"],
        inflation = config["orthofinder"]["inflation"]
    container:
        "docker://quay.io/biocontainers/orthofinder:3.1.5--hdfd78af_0"
    threads: config["orthofinder"]["threads"]
    shell:
        """
        mkdir -p {params.outdir}/input
        cp {input.proteins} {params.outdir}/input/
        orthofinder \
            -f {params.outdir}/input \
            -S {params.search_program} \
            -M {params.method} \
            -I {params.inflation} \
            -t {threads}
        touch {output.done}
        """
