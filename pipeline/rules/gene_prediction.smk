# GENE PREDICTION RULE
# Tool: Pyrodigal
# Input: polished.fasta
# Output: genes.faa, genes.gff

rule pyrodigal:
    input:
        polished = "prism_outputs/03_polishing/medaka/polished.fasta"
    output:
        proteins = "prism_outputs/04_gene_prediction/pyrodigal/genes.faa",
        gff = "prism_outputs/04_gene_prediction/pyrodigal/genes.gff"
    params:
        procedure = config["pyrodigal"]["procedure"],
        translation_table = config["pyrodigal"]["translation_table"]
    container:
        "docker://quay.io/biocontainers/pyrodigal:3.7.1--py313h8c92656_1"
    shell:
        """
        pyrodigal \
            -i {input.polished} \
            -a {output.proteins} \
            -f gff \
            -o {output.gff} \
            -p {params.procedure} \
            -g {params.translation_table}
        """
