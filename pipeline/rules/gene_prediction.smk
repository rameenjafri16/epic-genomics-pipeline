# GENE PREDICTION RULE
# Tool: Pyrodigal
# Input: polished.fasta
# Output: genes.faa, genes.gff

rule pyrodigal:
    input:
        polished = "runs/{sample}/03_polishing/medaka/polished.fasta"
    output:
        proteins = "runs/{sample}/04_gene_prediction/pyrodigal/genes.faa",
        gff = "runs/{sample}/04_gene_prediction/pyrodigal/genes.gff"
    params:
        procedure = config["pyrodigal"]["procedure"],
        translation_table = config["pyrodigal"]["translation_table"]
    conda:
        "../envs/pyrodigal.yaml"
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
