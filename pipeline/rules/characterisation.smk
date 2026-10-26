# CHARACTERISATION RULES
# eggNOG-mapper, RGI/CARD, antiSMASH
# Run after Bakta annotation on polished genome

rule eggnog:
    input:
        proteins = "prism_outputs/05_annotation/bakta/polished.faa"
    output:
        annotations = "prism_outputs/05_annotation/eggnog/polished.emapper.annotations",
        done        = "prism_outputs/05_annotation/eggnog/eggnog.done"
    params:
        db     = config["eggnog"]["database"],
        outdir = "prism_outputs/05_annotation/eggnog",
        prefix = "polished"
    container:
        "docker://quay.io/biocontainers/eggnog-mapper:2.1.13--pyhdfd78af_2"
    threads: config["eggnog"]["threads"]
    shell:
        """
        mkdir -p {params.outdir}
        emapper.py \
            -i {input.proteins} \
            --itype proteins \
            -o {params.prefix} \
            --output_dir {params.outdir} \
            --data_dir {params.db} \
            --cpu {threads} \
            --dmnd_db {params.db}/eggnog_proteins.dmnd \
            --override \
            --go_evidence all \
            --target_orthologs all \
            --seed_ortholog_evalue 0.001 \
            --seed_ortholog_score 60
        touch {output.done}
        """

rule rgi:
    input:
        fasta = "prism_outputs/03_polishing/medaka/polished.fasta"
    output:
        json = "prism_outputs/05_annotation/rgi/rgi_results.json",
        txt  = "prism_outputs/05_annotation/rgi/rgi_results.txt",
        done = "prism_outputs/05_annotation/rgi/rgi.done"
    params:
        db     = config["card"]["database"],
        outdir = "prism_outputs/05_annotation/rgi",
        prefix = "prism_outputs/05_annotation/rgi/rgi_results"
    container:
        "docker://quay.io/biocontainers/rgi:6.0.3--pyha8f3691_1"
    threads: config["card"]["threads"]
    shell:
        """
        mkdir -p {params.outdir}
        rgi load \
            --card_json {params.db}/card.json \
            --local
        rgi main \
            --input_sequence {input.fasta} \
            --output_file {params.prefix} \
            --input_type contig \
            --alignment_tool DIAMOND \
            --num_threads {threads} \
            --include_loose \
            --clean
        touch {output.done}
        """

rule antismash:
    input:
        fasta = "prism_outputs/03_polishing/medaka/polished.fasta"
    output:
        done = "prism_outputs/05_annotation/antismash/antismash.done"
    params:
        db     = config["antismash"]["database"],
        outdir = "prism_outputs/05_annotation/antismash"
    container:
        "docker://quay.io/biocontainers/antismash-lite:7.1.0--pyhdfd78af_0"
    threads: config["antismash"]["threads"]
    shell:
        """
        mkdir -p {params.outdir}
        antismash \
            --cpus {threads} \
            --databases {params.db} \
            --output-dir {params.outdir} \
            --genefinding-tool prodigal \
            --enable-all-orfs \
            {input.fasta} || true
        touch {output.done}
        """

rule interproscan:
    input:
        proteins = "prism_outputs/05_annotation/bakta/polished.faa"
    output:
        tsv  = "prism_outputs/05_annotation/interproscan/polished.faa.tsv",
        done = "prism_outputs/05_annotation/interproscan/interproscan.done"
    params:
        outdir = "prism_outputs/05_annotation/interproscan",
        sif    = "/project/def-cottenie/rjafri/containers/interproscan-5.59_91.0.sif"
    threads: config["interproscan"]["threads"]
    shell:
        """
        mkdir -p {params.outdir}
        export APPTAINERENV_PREPEND_PATH=/home/rjafri/epic-genomics-pipeline/pipeline/scripts/ps_shim
        apptainer exec \
            --bind /project --bind /scratch \
            --bind /project/def-cottenie/rjafri/databases/interproscan_5.59/data:/usr/local/share/InterProScan/data \
            {params.sif} \
            interproscan.sh \
            -i {input.proteins} \
            -d {params.outdir} \
            -f TSV \
            -goterms \
            -pa \
            -cpu {threads} \
            -dp \
            -t p \
            -appl Pfam,Gene3D,TIGRFAM,Coils,ProSitePatterns,ProSiteProfiles,SMART,HAMAP
        touch {output.done}
        """
