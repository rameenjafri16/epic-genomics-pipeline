# ============================================================
# PREPROCESSING RULES
# Stage 0 — Read QC and optional cleaning
#
# Default (always):
#   NanoQ  — fast read stats
#   PycoQC — HTML QC report (requires sequencing_summary.txt)
#
# Optional (--preprocess flag):
#   porechop — adapter trimming
#   filtlong — quality/length filtering
#   both     — porechop then filtlong
# ============================================================

import os

# ── NanoQ — always runs, stats only, no reads modified ──────
rule nanoq:
    input:
        reads = "runs/{sample}/input/reads.fastq.gz"
    output:
        stats = "runs/{sample}/00_preprocessing/nanoq/raw_stats.json",
        done  = "runs/{sample}/00_preprocessing/nanoq/nanoq.done"
    container:
        "docker://quay.io/biocontainers/nanoq:0.10.0--hec16e2b_1"
    threads: 4
    shell:
        """
        nanoq \
            --input {input.reads} \
            --json \
            --stats \
            --report {output.stats} && \
        touch {output.done}
        """

# ── PycoQC — always runs if sequencing summary present ──────
rule pycoqc:
    input:
        reads   = "runs/{sample}/input/reads.fastq.gz",
        summary = "runs/{sample}/input/sequencing_summary.txt"
    output:
        html = "runs/{sample}/00_preprocessing/pycoqc/pycoqc_report.html",
        json = "runs/{sample}/00_preprocessing/pycoqc/pycoqc_report.json",
        done = "runs/{sample}/00_preprocessing/pycoqc/pycoqc.done"
    container:
        "docker://quay.io/biocontainers/pycoqc:2.5.2--py_0"
    shell:
        """
        pycoQC \
            --summary_file {input.summary} \
            --html_outfile {output.html} \
            --json_outfile {output.json}
        touch {output.done}
        """

# ── PycoQC missing summary — graceful error ─────────────────
rule pycoqc_missing_summary:
    input:
        reads = "runs/{sample}/input/reads.fastq.gz"
    output:
        done  = "runs/{sample}/00_preprocessing/pycoqc/pycoqc.done"
    run:
        summary = f"runs/{wildcards.sample}/input/sequencing_summary.txt"
        print("")
        print(f"  ⚠  PycoQC skipped for {wildcards.sample} — sequencing_summary.txt not found.")
        print(f"     To enable PycoQC, place your sequencing summary at:")
        print(f"     runs/{wildcards.sample}/input/sequencing_summary.txt")
        print(f"     and re-run.")
        print("")
        with open(output.done, 'w') as f:
            f.write(f"PycoQC skipped — sequencing_summary.txt not found for {wildcards.sample}\n")

# ── NanoPlot — always runs, beautiful read QC HTML report ───
rule nanoplot:
    input:
        reads = "runs/{sample}/input/reads.fastq.gz"
    output:
        html  = "runs/{sample}/00_preprocessing/nanoplot/NanoPlot-NanoPlot-report.html",
        done  = "runs/{sample}/00_preprocessing/nanoplot/nanoplot.done"
    params:
        outdir = "runs/{sample}/00_preprocessing/nanoplot"
    container:
        "docker://quay.io/biocontainers/nanoplot:1.47.1--pyhdfd78af_0"
    threads: 4
    shell:
        """
        NanoPlot \
            --fastq {input.reads} \
            --outdir {params.outdir} \
            --threads {threads} \
            --plots dot \
            --N50 \
            --title "{wildcards.sample}" \
            --prefix NanoPlot-
        touch {output.done}
        """

# ── Porechop — optional, --preprocess porechop or both ──────
rule porechop:
    input:
        reads = "runs/{sample}/input/reads.fastq.gz"
    output:
        reads = "runs/{sample}/00_preprocessing/porechop/trimmed_reads.fastq.gz",
        done  = "runs/{sample}/00_preprocessing/porechop/porechop.done"
    params:
        threads = config["preprocessing"].get("porechop_threads", 8)
    container:
        "docker://quay.io/biocontainers/porechop:0.2.4--py311he264feb_9"
    threads: config["preprocessing"].get("porechop_threads", 8)
    shell:
        """
        porechop \
            --input {input.reads} \
            --output {output.reads} \
            --threads {threads}
        touch {output.done}
        """

# ── Filtlong — optional, --preprocess filtlong ───────────────
rule filtlong_only:
    input:
        reads = "runs/{sample}/input/reads.fastq.gz"
    output:
        reads = "runs/{sample}/00_preprocessing/filtlong/filtered_reads.fastq.gz",
        done  = "runs/{sample}/00_preprocessing/filtlong/filtlong.done"
    params:
        min_length  = config["preprocessing"].get("filtlong_min_length", 1000),
        min_quality = config["preprocessing"].get("filtlong_min_mean_q", 8),
        target_bases = config["preprocessing"].get("filtlong_target_bases", "")
    container:
        "docker://quay.io/biocontainers/filtlong:0.2.1--hd03093a_1"
    shell:
        """
        target_flag=""
        if [ -n "{params.target_bases}" ]; then
            target_flag="--target_bases {params.target_bases}"
        fi
        filtlong \
            --min_length {params.min_length} \
            --min_mean_q {params.min_quality} \
            $target_flag \
            {input.reads} | gzip > {output.reads} && \
        touch {output.done}
        """

# ── Filtlong after Porechop — --preprocess both ──────────────
rule filtlong_after_porechop:
    input:
        reads = "runs/{sample}/00_preprocessing/porechop/trimmed_reads.fastq.gz"
    output:
        reads = "runs/{sample}/00_preprocessing/both/filtered_reads.fastq.gz",
        done  = "runs/{sample}/00_preprocessing/both/filtlong.done"
    params:
        min_length   = config["preprocessing"].get("filtlong_min_length", 1000),
        min_quality  = config["preprocessing"].get("filtlong_min_mean_q", 8),
        target_bases = config["preprocessing"].get("filtlong_target_bases", "")
    container:
        "docker://quay.io/biocontainers/filtlong:0.2.1--hd03093a_1"
    shell:
        """
        target_flag=""
        if [ -n "{params.target_bases}" ]; then
            target_flag="--target_bases {params.target_bases}"
        fi
        filtlong \
            --min_length {params.min_length} \
            --min_mean_q {params.min_quality} \
            $target_flag \
            {input.reads} | gzip > {output.reads} && \
        touch {output.done}
        """

# ── NanoQ post-processing — runs after any cleaning step ────
rule nanoq_post:
    input:
        reads = lambda wildcards: get_assembly_reads(wildcards)
    output:
        stats = "runs/{sample}/00_preprocessing/nanoq/cleaned_stats.json",
        done  = "runs/{sample}/00_preprocessing/nanoq/nanoq_post.done"
    container:
        "docker://quay.io/biocontainers/nanoq:0.10.0--hec16e2b_1"
    threads: 4
    shell:
        """
        nanoq \
            --input {input.reads} \
            --json \
            --stats \
            --report {output.stats} && \
        touch {output.done}
        """
