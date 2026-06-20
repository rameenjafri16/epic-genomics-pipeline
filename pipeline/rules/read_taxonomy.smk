# ============================================================
# READ-LEVEL TAXONOMY RULES
# Tools: Kraken2, Bracken
# Input: reads.fastq.gz
# Output: taxonomy report, abundance estimation,
#         classified and unclassified reads
# ============================================================

rule kraken2:
    input:
        reads = "runs/{sample}/input/reads.fastq.gz"
    output:
        report = "runs/{sample}/00_read_taxonomy/kraken2/kraken_report.txt",
        output = "runs/{sample}/00_read_taxonomy/kraken2/kraken_output.txt",
        classified = "runs/{sample}/00_read_taxonomy/kraken2/classified.fastq",
        unclassified = "runs/{sample}/00_read_taxonomy/kraken2/unclassified.fastq"
    params:
        database = config["kraken2"]["database"],
        confidence = config["kraken2"]["confidence"]
    conda:
        #"../envs/kraken2.yaml"
        "kraken2_env"
    threads: config["kraken2"]["threads"]
    shell:
        """
        kraken2 \
            --db {params.database} \
            --threads {threads} \
            --confidence {params.confidence} \
            --classified-out {output.classified} \
            --unclassified-out {output.unclassified} \
            --output {output.output} \
            --report {output.report} \
            --gzip-compressed \
            {input.reads}
        """

rule bracken:
    input:
        report = "runs/{sample}/00_read_taxonomy/kraken2/kraken_report.txt"
    output:
        bracken = "runs/{sample}/00_read_taxonomy/bracken/bracken_output.txt",
        report = "runs/{sample}/00_read_taxonomy/bracken/bracken_report.txt"
    params:
        database = config["kraken2"]["database"],
        level = config["bracken"]["level"],
        threshold = config["bracken"]["threshold"],
        read_length = config["bracken"]["read_length"]
    conda:
        "kraken2_env"
        #"../envs/kraken2.yaml"
    shell:
        """
        CLASSIFIED=$(grep -v "^%" {input.report} | \
            awk '$4 != "U"' | awk '{{sum += $2}} END {{print sum+0}}')
        if [ "$CLASSIFIED" -lt "{params.threshold}" ]; then
            echo "Not enough classified reads for Bracken ($CLASSIFIED < {params.threshold}). Skipping."
            echo "insufficient_reads" > {output.bracken}
            echo "insufficient_reads" > {output.report}
        else
            bracken \
                -d {params.database} \
                -i {input.report} \
                -o {output.bracken} \
                -w {output.report} \
                -l {params.level} \
                -t {params.threshold} \
                -r {params.read_length}
        fi
        """

rule novel_fraction_report:
    input:
        report = "runs/{sample}/00_read_taxonomy/kraken2/kraken_report.txt"
    output:
        novel_report = "runs/{sample}/00_read_taxonomy/novel_fraction_report.txt"
    params:
        threshold = config["kraken2"].get("novel_fraction_threshold", 0.3),
        action = config["kraken2"].get("novel_action", "warn")
    run:
        import sys

        # Parse kraken report for unclassified fraction
        unclassified_pct = 0.0
        with open(input.report) as f:
            for line in f:
                parts = line.strip().split('\t')
                if len(parts) >= 6 and parts[5].strip() == "unclassified":
                    unclassified_pct = float(parts[0])
                    break

        novel_fraction = unclassified_pct / 100.0

        with open(output.novel_report, 'w') as f:
            f.write(f"Novel fraction report\n")
            f.write(f"====================\n")
            f.write(f"Sample: {wildcards.sample}\n")
            f.write(f"Unclassified reads: {unclassified_pct:.2f}%\n")
            f.write(f"Threshold: {params.threshold * 100:.1f}%\n\n")

            if novel_fraction > params.threshold:
                msg = f"WARNING: {unclassified_pct:.1f}% of reads are unclassified — exceeds threshold of {params.threshold * 100:.1f}%"
                f.write(msg + "\n")
                print(f"\n\033[1;33m  ⚠  {msg}\033[0m\n", file=sys.stderr)
                if params.action == "stop":
                    f.write("Pipeline halted by user setting novel_action=stop\n")
                    raise Exception(f"Novel fraction too high for sample {wildcards.sample}. Set --novel-action warn to continue anyway.")
            else:
                msg = f"OK: Novel fraction {unclassified_pct:.1f}% is within expected range."
                f.write(msg + "\n")
                print(f"\n\033[0;32m  ✓  {msg}\033[0m\n", file=sys.stderr)

rule read_taxonomy_done:
    input:
        bracken = "runs/{sample}/00_read_taxonomy/bracken/bracken_output.txt",
        novel = "runs/{sample}/00_read_taxonomy/novel_fraction_report.txt"
    output:
        done = "runs/{sample}/00_read_taxonomy/read_taxonomy.done"
    shell:
        "touch {output.done}"
