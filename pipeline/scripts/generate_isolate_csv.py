#!/usr/bin/env python3
"""
PRISM — Isolate Results CSV Generator
Generates one diagnostic CSV per isolate tracking all pipeline outputs and key metrics.
Usage: python generate_isolate_csv.py --sample AF5_rescued --runs_dir runs/ --output AF5_rescued_results.csv
"""

import argparse
import csv
import os
import re
from datetime import datetime


def get_timestamp(filepath):
    """Get file modification timestamp."""
    try:
        ts = os.path.getmtime(filepath)
        return datetime.fromtimestamp(ts).strftime("%Y-%m-%d %H:%M:%S")
    except:
        return ""


def make_row(stage_number, stage_name, tool, input_files, output_file,
             file_exists, metric_name, metric_value, metric_unit,
             parse_status, run_timestamp, notes):
    return {
        "stage_number": stage_number,
        "stage_name": stage_name,
        "tool": tool,
        "input_files": input_files,
        "output_file": output_file,
        "file_exists": file_exists,
        "metric_name": metric_name,
        "metric_value": metric_value,
        "metric_unit": metric_unit,
        "parse_status": parse_status,
        "run_timestamp": run_timestamp,
        "notes": notes
    }


def parse_flye(sample, runs_dir):
    """Parse Flye assembly outputs."""
    rows = []
    stage = 1
    stage_name = "Assembly"
    tool = "Flye 2.9.6"
    flye_dir = os.path.join(runs_dir, sample, "01_assembly", "flye")
    input_files = os.path.join(runs_dir, sample, "input", "reads.fastq.gz")

    # assembly.fasta
    fasta = os.path.join(flye_dir, "assembly.fasta")
    exists = os.path.exists(fasta)
    rows.append(make_row(
        stage, stage_name, tool, input_files,
        "assembly.fasta", exists,
        "", "", "",
        "ok" if exists else "missing",
        get_timestamp(fasta) if exists else "",
        ""
    ))

    # assembly_info.txt — per contig stats + summary
    info = os.path.join(flye_dir, "assembly_info.txt")
    exists = os.path.exists(info)
    if exists:
        try:
            contigs = []
            with open(info) as f:
                for line in f:
                    if line.startswith("#"):
                        continue
                    parts = line.strip().split()
                    if len(parts) >= 4:
                        contigs.append({
                            "name": parts[0],
                            "length": int(parts[1]),
                            "coverage": float(parts[2]),
                            "circular": parts[3]
                        })

            total_length = sum(c["length"] for c in contigs)
            n_contigs = len(contigs)
            sorted_lengths = sorted([c["length"] for c in contigs], reverse=True)
            cumsum = 0
            n50 = 0
            for l in sorted_lengths:
                cumsum += l
                if cumsum >= total_length / 2:
                    n50 = l
                    break
            largest = max(c["length"] for c in contigs)
            mean_cov = sum(c["length"] * c["coverage"] for c in contigs) / total_length
            circular = sum(1 for c in contigs if c["circular"] == "Y")
            ts = get_timestamp(info)

            for metric, value, unit, note in [
                ("contigs", n_contigs, "count", ""),
                ("total_length", total_length, "bp", ""),
                ("largest_contig", largest, "bp", ""),
                ("n50", n50, "bp", ""),
                ("mean_coverage", round(mean_cov, 1), "x", ""),
                ("circular_contigs", circular, "count", ""),
            ]:
                rows.append(make_row(
                    stage, stage_name, tool, input_files,
                    "assembly_info.txt", True,
                    metric, value, unit,
                    "ok", ts, note
                ))

        except Exception as e:
            rows.append(make_row(
                stage, stage_name, tool, input_files,
                "assembly_info.txt", True,
                "", "", "",
                f"parse_error: {e}",
                get_timestamp(info), ""
            ))
    else:
        rows.append(make_row(
            stage, stage_name, tool, input_files,
            "assembly_info.txt", False,
            "", "", "", "missing", "", ""
        ))

    # flye.log — summary stats
    log = os.path.join(flye_dir, "flye.log")
    exists = os.path.exists(log)
    if exists:
        try:
            metrics = {}
            with open(log) as f:
                content = f.read()
            patterns = {
                "total_length_log": (r"Total length:\s+(\d+)", "bp"),
                "fragments": (r"Fragments:\s+(\d+)", "count"),
                "fragments_n50": (r"Fragments N50:\s+(\d+)", "bp"),
                "largest_fragment": (r"Largest frg:\s+(\d+)", "bp"),
                "mean_coverage_log": (r"Mean coverage:\s+(\d+)", "x"),
            }
            ts = get_timestamp(log)
            for metric, (pattern, unit) in patterns.items():
                m = re.search(pattern, content)
                value = m.group(1) if m else ""
                rows.append(make_row(
                    stage, stage_name, tool, input_files,
                    "flye.log", True,
                    metric, value, unit,
                    "ok" if m else "not_found",
                    ts, ""
                ))
        except Exception as e:
            rows.append(make_row(
                stage, stage_name, tool, input_files,
                "flye.log", True,
                "", "", "",
                f"parse_error: {e}",
                get_timestamp(log), ""
            ))
    else:
        rows.append(make_row(
            stage, stage_name, tool, input_files,
            "flye.log", False,
            "", "", "", "missing", "", ""
        ))
# additional output files — existence check only
    for fname in ["assembly_graph.gfa", "assembly_graph.gv", "params.json"]:
        fpath = os.path.join(flye_dir, fname)
        exists = os.path.exists(fpath)
        note = "records exact Flye run parameters" if fname == "params.json" else ""
        rows.append(make_row(
            stage, stage_name, tool, input_files,
            fname, exists,
            "", "", "",
            "ok" if exists else "missing",
            get_timestamp(fpath) if exists else "", note
        ))
    return rows


def parse_quast(sample, runs_dir):
    """Parse QUAST assembly QC outputs."""
    rows = []
    stage = 2
    stage_name = "QC on assembly"
    tool = "QUAST 5.3.0"
    quast_dir = os.path.join(runs_dir, sample, "02_quast")
    input_files = os.path.join(runs_dir, sample, "01_assembly", "flye", "assembly.fasta")

    # report.tsv — main metrics file
    tsv = os.path.join(quast_dir, "report.tsv")
    exists = os.path.exists(tsv)
    if exists:
        try:
            ts = get_timestamp(tsv)
            with open(tsv) as f:
                for line in f:
                    parts = line.strip().split("\t")
                    if len(parts) != 2:
                        continue
                    metric_name = parts[0].strip()
                    metric_value = parts[1].strip()
                    if metric_name == "Assembly":
                        continue

                    # determine unit
                    if "(%)" in metric_name:
                        unit = "%"
                    elif "length" in metric_name.lower():
                        unit = "bp"
                    else:
                        unit = ""

                    # flag high N content
                    note = ""
                    if metric_name == "# N's per 100 kbp":
                        try:
                            if float(metric_value) > 0:
                                note = "Ns present in assembly"
                        except:
                            pass

                    rows.append(make_row(
                        stage, stage_name, tool, input_files,
                        "report.tsv", True,
                        metric_name, metric_value, unit,
                        "ok", ts, note
                    ))
        except Exception as e:
            rows.append(make_row(
                stage, stage_name, tool, input_files,
                "report.tsv", True,
                "", "", "",
                f"parse_error: {e}",
                get_timestamp(tsv), ""
            ))
    else:
        rows.append(make_row(
            stage, stage_name, tool, input_files,
            "report.tsv", False,
            "", "", "", "missing", "", ""
        ))

    # other output files — existence check only
    for fname in ["report.html", "report.pdf", "report.txt",
                  "transposed_report.tsv", "icarus.html"]:
        fpath = os.path.join(quast_dir, fname)
        exists = os.path.exists(fpath)
        rows.append(make_row(
            stage, stage_name, tool, input_files,
            fname, exists,
            "", "", "",
            "ok" if exists else "missing",
            get_timestamp(fpath) if exists else "", ""
        ))

    return rows

def parse_medaka(sample, runs_dir):
    """Parse Medaka polishing outputs."""
    rows = []
    stage = 3
    stage_name = "Polishing"
    tool = "Medaka 2.2.2"
    medaka_dir = os.path.join(runs_dir, sample, "03_polishing", "medaka")
    input_files = (
        os.path.join(runs_dir, sample, "01_assembly", "flye", "assembly.fasta")
        + ";" +
        os.path.join(runs_dir, sample, "input", "reads.fastq.gz")
    )

    # polished.fasta — parse genome size and contig count
    fasta = os.path.join(medaka_dir, "polished.fasta")
    exists = os.path.exists(fasta)
    if exists:
        try:
            ts = get_timestamp(fasta)
            total_length = 0
            n_contigs = 0
            with open(fasta) as f:
                for line in f:
                    if line.startswith(">"):
                        n_contigs += 1
                    else:
                        total_length += len(line.strip())

            for metric, value, unit in [
                ("polished_genome_size", total_length, "bp"),
                ("polished_contigs", n_contigs, "count"),
            ]:
                rows.append(make_row(
                    stage, stage_name, tool, input_files,
                    "polished.fasta", True,
                    metric, value, unit,
                    "ok", ts, ""
                ))

            n_count = 0
            n_runs = 0
            in_n_run = False
            with open(fasta) as f2:
                for line in f2:
                    if line.startswith(">"):
                        if in_n_run:
                            in_n_run = False
                        continue
                    for char in line.strip().upper():
                        if char == "N":
                            n_count += 1
                            if not in_n_run:
                                n_runs += 1
                                in_n_run = True
                        else:
                            in_n_run = False

            n_per_100kb = round((n_count / total_length) * 100000, 2) if total_length > 0 else 0
            note_n = "no unknown bases" if n_count == 0 else f"{n_runs} N-runs detected"

            for metric, value, unit, note in [
                ("total_N_bases", n_count, "bp", note_n),
                ("N_runs", n_runs, "count", note_n),
                ("Ns_per_100kbp", n_per_100kb, "per 100kbp", note_n),
            ]:
                rows.append(make_row(
                    stage, stage_name, tool, input_files,
                    "polished.fasta", True,
                    metric, value, unit,
                    "ok", ts, note
                ))
        except Exception as e:
            rows.append(make_row(
                stage, stage_name, tool, input_files,
                "polished.fasta", True,
                "", "", "",
                f"parse_error: {e}",
                get_timestamp(fasta), ""
            ))
    else:
        rows.append(make_row(
            stage, stage_name, tool, input_files,
            "polished.fasta", False,
            "", "", "", "missing", "", ""
        ))

    # gaps bed file — count gaps and flag if present
    bed = os.path.join(medaka_dir, "consensus.fasta.gaps_in_draft_coords.bed")
    exists = os.path.exists(bed)
    if exists:
        try:
            ts = get_timestamp(bed)
            with open(bed) as f:
                gaps = [l.strip() for l in f if l.strip()]
            note = f"{len(gaps)} gap regions detected" if gaps else "no gaps"
            rows.append(make_row(
                stage, stage_name, tool, input_files,
                "consensus.fasta.gaps_in_draft_coords.bed", True,
                "gap_regions", len(gaps), "count",
                "ok", ts, note
            ))
        except Exception as e:
            rows.append(make_row(
                stage, stage_name, tool, input_files,
                "consensus.fasta.gaps_in_draft_coords.bed", True,
                "", "", "",
                f"parse_error: {e}",
                get_timestamp(bed), ""
            ))
    else:
        rows.append(make_row(
            stage, stage_name, tool, input_files,
            "consensus.fasta.gaps_in_draft_coords.bed", False,
            "", "", "", "missing", "", ""
        ))

    # existence checks for remaining files
    for fname in ["calls_to_draft.bam", "calls_to_draft.bam.bai", "consensus_probs.hdf"]:
        fpath = os.path.join(medaka_dir, fname)
        exists = os.path.exists(fpath)
        rows.append(make_row(
            stage, stage_name, tool, input_files,
            fname, exists,
            "", "", "",
            "ok" if exists else "missing",
            get_timestamp(fpath) if exists else "", ""
        ))
    return rows

def parse_pyrodigal(sample, runs_dir):
    """Parse Pyrodigal gene prediction outputs."""
    rows = []
    stage = 4
    stage_name = "Gene prediction"
    tool = "Pyrodigal 3.7.1"
    pyro_dir = os.path.join(runs_dir, sample, "04_gene_prediction", "pyrodigal")
    input_files = os.path.join(runs_dir, sample, "03_polishing", "medaka", "polished.fasta")

    # genes.faa — protein count and length stats
    faa = os.path.join(pyro_dir, "genes.faa")
    exists = os.path.exists(faa)
    if exists:
        try:
            ts = get_timestamp(faa)
            proteins = 0
            lengths = []
            current_len = 0
            with open(faa) as f:
                for line in f:
                    if line.startswith(">"):
                        if current_len > 0:
                            lengths.append(current_len)
                        proteins += 1
                        current_len = 0
                    else:
                        current_len += len(line.strip().rstrip("*"))
                if current_len > 0:
                    lengths.append(current_len)

            avg_len = round(sum(lengths) / len(lengths), 1) if lengths else 0
            min_len = min(lengths) if lengths else 0
            max_len = max(lengths) if lengths else 0

            for metric, value, unit in [
                ("predicted_proteins", proteins, "count"),
                ("avg_protein_length", avg_len, "aa"),
                ("min_protein_length", min_len, "aa"),
                ("max_protein_length", max_len, "aa"),
            ]:
                rows.append(make_row(
                    stage, stage_name, tool, input_files,
                    "genes.faa", True,
                    metric, value, unit,
                    "ok", ts, ""
                ))
        except Exception as e:
            rows.append(make_row(
                stage, stage_name, tool, input_files,
                "genes.faa", True,
                "", "", "",
                f"parse_error: {e}",
                get_timestamp(faa), ""
            ))
    else:
        rows.append(make_row(
            stage, stage_name, tool, input_files,
            "genes.faa", False,
            "", "", "", "missing", "", ""
        ))

    # genes.gff — partial genes, start types, translation table
    gff = os.path.join(pyro_dir, "genes.gff")
    exists = os.path.exists(gff)
    if exists:
        try:
            ts = get_timestamp(gff)
            total_cds = 0
            partial = 0
            start_types = {}
            transl_table = ""
            gc_content = ""
            with open(gff) as f:
                for line in f:
                    if line.startswith("# Model Data"):
                        m = re.search(r"transl_table=(\d+)", line)
                        if m:
                            transl_table = m.group(1)
                        m = re.search(r"gc_cont=([\d.]+)", line)
                        if m:
                            gc_content = m.group(1)
                    if line.startswith("#") or not line.strip():
                        continue
                    parts = line.strip().split("\t")
                    if len(parts) < 9:
                        continue
                    total_cds += 1
                    attrs = parts[8]
                    m = re.search(r"partial=(\d+)", attrs)
                    if m and m.group(1) != "00":
                        partial += 1
                    m = re.search(r"start_type=(\w+)", attrs)
                    if m:
                        st = m.group(1)
                        start_types[st] = start_types.get(st, 0) + 1

            partial_pct = round((partial / total_cds) * 100, 1) if total_cds > 0 else 0
            start_type_str = "; ".join(f"{k}:{v}" for k, v in sorted(start_types.items(), key=lambda x: -x[1]))

            for metric, value, unit, note in [
                ("total_CDS", total_cds, "count", ""),
                ("partial_genes", partial, "count", f"{partial_pct}% of CDS"),
                ("translation_table", transl_table, "", ""),
                ("gc_content", gc_content, "%", ""),
                ("start_types", start_type_str, "", ""),
            ]:
                rows.append(make_row(
                    stage, stage_name, tool, input_files,
                    "genes.gff", True,
                    metric, value, unit,
                    "ok", ts, note
                ))
        except Exception as e:
            rows.append(make_row(
                stage, stage_name, tool, input_files,
                "genes.gff", True,
                "", "", "",
                f"parse_error: {e}",
                get_timestamp(gff), ""
            ))
    else:
        rows.append(make_row(
            stage, stage_name, tool, input_files,
            "genes.gff", False,
            "", "", "", "missing", "", ""
        ))

    return rows

def parse_bakta(sample, runs_dir):
    """Parse Bakta annotation outputs."""
    rows = []
    stage = 5
    stage_name = "Annotation"
    tool = "Bakta 1.12.0"
    bakta_dir = os.path.join(runs_dir, sample, "05_annotation", "bakta")
    input_files = os.path.join(runs_dir, sample, "03_polishing", "medaka", "polished.fasta")

    # polished.txt — main summary
    txt = os.path.join(bakta_dir, "polished.txt")
    exists = os.path.exists(txt)
    if exists:
        try:
            ts = get_timestamp(txt)
            metrics = {}
            with open(txt) as f:
                for line in f:
                    line = line.strip()
                    if ":" in line:
                        key, _, val = line.partition(":")
                        metrics[key.strip()] = val.strip()

            extract = [
                ("Length", "genome_length", "bp", ""),
                ("Count", "contig_count", "count", ""),
                ("GC", "gc_content", "%", ""),
                ("N50", "n50", "bp", ""),
                ("N90", "n90", "bp", ""),
                ("N ratio", "n_ratio", "", ""),
                ("coding density", "coding_density", "%", ""),
                ("tRNAs", "tRNAs", "count", ""),
                ("tmRNAs", "tmRNAs", "count", ""),
                ("rRNAs", "rRNAs", "count", ""),
                ("ncRNAs", "ncRNAs", "count", ""),
                ("ncRNA regions", "ncRNA_regions", "count", ""),
                ("CRISPR arrays", "CRISPR_arrays", "count", ""),
                ("CDSs", "CDSs", "count", ""),
                ("pseudogenes", "pseudogenes", "count", ""),
                ("hypotheticals", "hypotheticals", "count", ""),
                ("sORFs", "sORFs", "count", ""),
                ("gaps", "gaps", "count", ""),
                ("oriCs", "oriCs", "count", ""),
                ("oriVs", "oriVs", "count", ""),
                ("oriTs", "oriTs", "count", ""),
            ]

            for txt_key, metric_name, unit, note in extract:
                value = metrics.get(txt_key, "")
                rows.append(make_row(
                    stage, stage_name, tool, input_files,
                    "polished.txt", True,
                    metric_name, value, unit,
                    "ok" if value else "not_found",
                    ts, note
                ))

            # derived metric — hypothetical fraction
            try:
                hyp = int(metrics.get("hypotheticals", 0))
                cds = int(metrics.get("CDSs", 0))
                if cds > 0:
                    hyp_pct = round((hyp / cds) * 100, 1)
                    note = "high novelty" if hyp_pct > 50 else ""
                    rows.append(make_row(
                        stage, stage_name, tool, input_files,
                        "polished.txt", True,
                        "hypothetical_fraction", hyp_pct, "%",
                        "ok", ts, note
                    ))
            except:
                pass

        except Exception as e:
            rows.append(make_row(
                stage, stage_name, tool, input_files,
                "polished.txt", True,
                "", "", "",
                f"parse_error: {e}",
                get_timestamp(txt), ""
            ))
    else:
        rows.append(make_row(
            stage, stage_name, tool, input_files,
            "polished.txt", False,
            "", "", "", "missing", "", ""
        ))

    # polished.tsv — count annotated vs hypothetical from full CDS table
    tsv = os.path.join(bakta_dir, "polished.tsv")
    exists = os.path.exists(tsv)
    if exists:
        try:
            ts = get_timestamp(tsv)
            total = 0
            hypothetical = 0
            annotated = 0
            with open(tsv) as f:
                for line in f:
                    if line.startswith("#") or not line.strip():
                        continue
                    parts = line.strip().split("\t")
                    if len(parts) < 8:
                        continue
                    total += 1
                    desc = parts[7] if len(parts) > 7 else ""
                    if "hypothetical" in desc.lower():
                        hypothetical += 1
                    else:
                        annotated += 1

            for metric, value, unit in [
                ("tsv_total_features", total, "count"),
                ("tsv_annotated", annotated, "count"),
                ("tsv_hypothetical", hypothetical, "count"),
            ]:
                rows.append(make_row(
                    stage, stage_name, tool, input_files,
                    "polished.tsv", True,
                    metric, value, unit,
                    "ok", ts, ""
                ))
        except Exception as e:
            rows.append(make_row(
                stage, stage_name, tool, input_files,
                "polished.tsv", True,
                "", "", "",
                f"parse_error: {e}",
                get_timestamp(tsv), ""
            ))
    else:
        rows.append(make_row(
            stage, stage_name, tool, input_files,
            "polished.tsv", False,
            "", "", "", "missing", "", ""
        ))

    # hypotheticals tsv — count and mol weight stats
    hyp_tsv = os.path.join(bakta_dir, "polished.hypotheticals.tsv")
    exists = os.path.exists(hyp_tsv)
    if exists:
        try:
            ts = get_timestamp(hyp_tsv)
            weights = []
            with open(hyp_tsv) as f:
                for line in f:
                    if line.startswith("#") or not line.strip():
                        continue
                    parts = line.strip().split("\t")
                    if len(parts) >= 7:
                        try:
                            weights.append(float(parts[6]))
                        except:
                            pass

            avg_weight = round(sum(weights) / len(weights), 1) if weights else 0
            rows.append(make_row(
                stage, stage_name, tool, input_files,
                "polished.hypotheticals.tsv", True,
                "hypothetical_count", len(weights), "count",
                "ok", ts, ""
            ))
            rows.append(make_row(
                stage, stage_name, tool, input_files,
                "polished.hypotheticals.tsv", True,
                "avg_mol_weight_kda", avg_weight, "kDa",
                "ok", ts, ""
            ))
        except Exception as e:
            rows.append(make_row(
                stage, stage_name, tool, input_files,
                "polished.hypotheticals.tsv", True,
                "", "", "",
                f"parse_error: {e}",
                get_timestamp(hyp_tsv), ""
            ))
    else:
        rows.append(make_row(
            stage, stage_name, tool, input_files,
            "polished.hypotheticals.tsv", False,
            "", "", "", "missing", "", ""
        ))

    # existence checks for remaining files
    for fname in ["polished.gbff", "polished.gff3", "polished.faa",
                  "polished.ffn", "polished.embl", "polished.png",
                  "polished.svg", "polished.json", "polished.inference.tsv",
                  "annotation.done"]:
        fpath = os.path.join(bakta_dir, fname)
        exists = os.path.exists(fpath)
        rows.append(make_row(
            stage, stage_name, tool, input_files,
            fname, exists,
            "", "", "",
            "ok" if exists else "missing",
            get_timestamp(fpath) if exists else "", ""
        ))

    return rows

def parse_checkm2(sample, runs_dir):
    """Parse CheckM2 quality assessment outputs."""
    rows = []
    stage = 6
    stage_name = "Quality assessment"
    tool = "CheckM2 1.1.0"
    checkm2_dir = os.path.join(runs_dir, sample, "06_qc", "checkm2")
    input_files = os.path.join(runs_dir, sample, "03_polishing", "medaka", "polished.fasta")

    tsv = os.path.join(checkm2_dir, "quality_report.tsv")
    exists = os.path.exists(tsv)
    if exists:
        try:
            ts = get_timestamp(tsv)
            with open(tsv) as f:
                lines = [l.strip() for l in f if l.strip()]
            if len(lines) >= 2:
                headers = lines[0].split("\t")
                values = lines[1].split("\t")
                pairs = dict(zip(headers, values))

                extract = [
                    ("Completeness", "completeness", "%",
                     "BELOW 90% threshold" if float(pairs.get("Completeness", 100)) < 90 else ""),
                    ("Contamination", "contamination", "%",
                     "ABOVE 5% threshold" if float(pairs.get("Contamination", 0)) > 5 else ""),
                    ("Completeness_Model_Used", "completeness_model", "", ""),
                    ("Translation_Table_Used", "translation_table", "", ""),
                    ("Coding_Density", "coding_density", "", ""),
                    ("Contig_N50", "contig_n50", "bp", ""),
                    ("Average_Gene_Length", "avg_gene_length", "aa",
                     str(round(float(pairs.get("Average_Gene_Length", 0)), 1))),
                    ("Genome_Size", "genome_size", "bp", ""),
                    ("GC_Content", "gc_content", "", ""),
                    ("Total_Coding_Sequences", "total_CDS", "count", ""),
                    ("Total_Contigs", "total_contigs", "count", ""),
                    ("Max_Contig_Length", "max_contig_length", "bp", ""),
                    ("Additional_Notes", "additional_notes", "", ""),
                ]

                for col, metric, unit, note in extract:
                    value = pairs.get(col, "")
                    rows.append(make_row(
                        stage, stage_name, tool, input_files,
                        "quality_report.tsv", True,
                        metric, value, unit,
                        "ok", ts, note
                    ))
        except Exception as e:
            rows.append(make_row(
                stage, stage_name, tool, input_files,
                "quality_report.tsv", True,
                "", "", "",
                f"parse_error: {e}",
                get_timestamp(tsv), ""
            ))
    else:
        rows.append(make_row(
            stage, stage_name, tool, input_files,
            "quality_report.tsv", False,
            "", "", "", "missing", "", ""
        ))

    # existence checks
    for fname in ["checkm2.log"]:
        fpath = os.path.join(checkm2_dir, fname)
        exists = os.path.exists(fpath)
        rows.append(make_row(
            stage, stage_name, tool, input_files,
            fname, exists,
            "", "", "",
            "ok" if exists else "missing",
            get_timestamp(fpath) if exists else "", ""
        ))

    return rows

def parse_busco(sample, runs_dir):
    """Parse BUSCO genome completeness outputs."""
    rows = []
    stage = 6
    stage_name = "Quality assessment"
    tool = "BUSCO 5.8.3"
    busco_dir = os.path.join(runs_dir, sample, "06_qc", "busco")
    input_files = os.path.join(runs_dir, sample, "03_polishing", "medaka", "polished.fasta")

    summary = os.path.join(busco_dir, "short_summary.specific.bacteria_odb10.busco.txt")
    exists = os.path.exists(summary)
    if exists:
        try:
            ts = get_timestamp(summary)
            with open(summary) as f:
                content = f.read()

            patterns = {
                "complete_buscos": (r"\t(\d+)\tComplete BUSCOs \(C\)", "count", ""),
                "complete_single_copy": (r"\t(\d+)\tComplete and single-copy BUSCOs \(S\)", "count", ""),
                "complete_duplicated": (r"\t(\d+)\tComplete and duplicated BUSCOs \(D\)", "count",
                                       "duplication may indicate contamination"),
                "fragmented_buscos": (r"\t(\d+)\tFragmented BUSCOs \(F\)", "count", ""),
                "missing_buscos": (r"\t(\d+)\tMissing BUSCOs \(M\)", "count", ""),
                "total_busco_groups": (r"\t(\d+)\tTotal BUSCO groups searched", "count", ""),
                "lineage": (r"lineage dataset is: (\S+)", "", ""),
                "mode": (r"BUSCO was run in mode: (\S+)", "", ""),
            }

            for metric, (pattern, unit, note) in patterns.items():
                m = re.search(pattern, content)
                value = m.group(1) if m else ""
                rows.append(make_row(
                    stage, stage_name, tool, input_files,
                    "short_summary.specific.bacteria_odb10.busco.txt", True,
                    metric, value, unit,
                    "ok" if m else "not_found",
                    ts, note
                ))

            # derived percentage metrics from the C:54.0%[S:54.0%,D:0.0%],F:35.5%,M:10.5% line
            m = re.search(r"C:([\d.]+)%\[S:([\d.]+)%,D:([\d.]+)%\],F:([\d.]+)%,M:([\d.]+)%", content)
            if m:
                for metric, value, note in [
                    ("pct_complete", m.group(1), "low if <90%" if float(m.group(1)) < 90 else ""),
                    ("pct_single_copy", m.group(2), ""),
                    ("pct_duplicated", m.group(3), "high if >5%" if float(m.group(3)) > 5 else ""),
                    ("pct_fragmented", m.group(4), ""),
                    ("pct_missing", m.group(5), ""),
                ]:
                    rows.append(make_row(
                        stage, stage_name, tool, input_files,
                        "short_summary.specific.bacteria_odb10.busco.txt", True,
                        metric, value, "%",
                        "ok", ts, note
                    ))

        except Exception as e:
            rows.append(make_row(
                stage, stage_name, tool, input_files,
                "short_summary.specific.bacteria_odb10.busco.txt", True,
                "", "", "",
                f"parse_error: {e}",
                get_timestamp(summary), ""
            ))
    else:
        rows.append(make_row(
            stage, stage_name, tool, input_files,
            "short_summary.specific.bacteria_odb10.busco.txt", False,
            "", "", "", "missing", "", ""
        ))

    # existence checks
    for fname in ["short_summary.specific.bacteria_odb10.busco.json", "busco.done"]:
        fpath = os.path.join(busco_dir, fname)
        exists = os.path.exists(fpath)
        rows.append(make_row(
            stage, stage_name, tool, input_files,
            fname, exists,
            "", "", "",
            "ok" if exists else "missing",
            get_timestamp(fpath) if exists else "", ""
        ))

    return rows

def parse_taxonomy(sample, runs_dir):
    """Parse taxonomy and phylogeny outputs."""
    rows = []
    stage = 7
    stage_name = "Taxonomy"
    tool = "vsearch + FastANI + MUSCLE + FastTree2"
    tax_dir = os.path.join(runs_dir, sample, "08_taxonomy")
    input_files = os.path.join(runs_dir, sample, "05_annotation", "bakta", "16S.fna")

    # vsearch taxonomy hit
    vsearch_tsv = os.path.join(tax_dir, "vsearch", "taxonomy_hit.tsv")
    exists = os.path.exists(vsearch_tsv)
    if exists:
        try:
            ts = get_timestamp(vsearch_tsv)
            hits = []
            with open(vsearch_tsv) as f:
                for line in f:
                    if not line.strip():
                        continue
                    parts = line.strip().split("\t")
                    if len(parts) >= 2:
                        taxonomy = parts[1]
                        identity = parts[2] if len(parts) > 2 else ""
                        hits.append((taxonomy, identity))

            if hits:
                # use first hit
                taxonomy, identity = hits[0]
                tax_parts = taxonomy.split(";")
                genus = tax_parts[5].strip() if len(tax_parts) > 5 else ""
                species = tax_parts[6].strip() if len(tax_parts) > 6 else ""

                for metric, value, unit, note in [
                    ("sixteens_hits", len(hits), "count", ""),
                    ("top_taxonomy", taxonomy, "", ""),
                    ("genus", genus, "", ""),
                    ("species", species, "", "uncultured — no reference genome" if "uncultured" in species else ""),
                    ("top_identity", identity, "%", ""),
                ]:
                    rows.append(make_row(
                        stage, stage_name, tool, input_files,
                        "taxonomy_hit.tsv", True,
                        metric, value, unit,
                        "ok", ts, note
                    ))

                # identity range across all hits
                identities = [float(h[1]) for h in hits if h[1]]
                if identities:
                    rows.append(make_row(
                        stage, stage_name, tool, input_files,
                        "taxonomy_hit.tsv", True,
                        "identity_range", f"{min(identities)}-{max(identities)}", "%",
                        "ok", ts, ""
                    ))
        except Exception as e:
            rows.append(make_row(
                stage, stage_name, tool, input_files,
                "taxonomy_hit.tsv", True,
                "", "", "",
                f"parse_error: {e}",
                get_timestamp(vsearch_tsv), ""
            ))
    else:
        rows.append(make_row(
            stage, stage_name, tool, input_files,
            "taxonomy_hit.tsv", False,
            "", "", "", "missing", "", ""
        ))

    # FastANI results
    ani_tsv = os.path.join(tax_dir, "fastani", "ani_results.tsv")
    exists = os.path.exists(ani_tsv)
    if exists:
        try:
            ts = get_timestamp(ani_tsv)
            with open(ani_tsv) as f:
                content = f.read().strip()

            if not content or content.startswith("NO_ANI_HIT"):
                rows.append(make_row(
                    stage, stage_name, tool, input_files,
                    "ani_results.tsv", True,
                    "ani_result", "no_hit", "",
                    "ok", ts,
                    "no reference genome found at any threshold — isolate is highly novel"
                ))
            else:
                lines = [l for l in content.split("\n") if l.strip()]
                best = lines[0].split("\t")
                ref = os.path.basename(best[1]) if len(best) > 1 else ""
                ani = best[2] if len(best) > 2 else ""
                rows.append(make_row(
                    stage, stage_name, tool, input_files,
                    "ani_results.tsv", True,
                    "best_ani_reference", ref, "",
                    "ok", ts, ""
                ))
                rows.append(make_row(
                    stage, stage_name, tool, input_files,
                    "ani_results.tsv", True,
                    "best_ani_value", ani, "%",
                    "ok", ts,
                    "same species if >95%" if ani and float(ani) > 95 else "below species threshold" if ani else ""
                ))
        except Exception as e:
            rows.append(make_row(
                stage, stage_name, tool, input_files,
                "ani_results.tsv", True,
                "", "", "",
                f"parse_error: {e}",
                get_timestamp(ani_tsv), ""
            ))
    else:
        rows.append(make_row(
            stage, stage_name, tool, input_files,
            "ani_results.tsv", False,
            "", "", "", "missing", "", ""
        ))

    # phylogenetic tree
    tree = os.path.join(tax_dir, "phylogeny", "tree.nwk")
    exists = os.path.exists(tree)
    if exists:
        try:
            ts = get_timestamp(tree)
            with open(tree) as f:
                content = f.read().strip()
            leaf_count = content.count(":")
            rows.append(make_row(
                stage, stage_name, tool, input_files,
                "tree.nwk", True,
                "tree_leaves", leaf_count, "count",
                "ok", ts, ""
            ))
        except Exception as e:
            rows.append(make_row(
                stage, stage_name, tool, input_files,
                "tree.nwk", True,
                "", "", "",
                f"parse_error: {e}",
                get_timestamp(tree), ""
            ))
    else:
        rows.append(make_row(
            stage, stage_name, tool, input_files,
            "tree.nwk", False,
            "", "", "", "missing", "", ""
        ))

    # existence checks
    for fname in ["taxonomy.done"]:
        fpath = os.path.join(tax_dir, fname)
        exists = os.path.exists(fpath)
        rows.append(make_row(
            stage, stage_name, tool, input_files,
            fname, exists,
            "", "", "",
            "ok" if exists else "missing",
            get_timestamp(fpath) if exists else "", ""
        ))

    return rows

def parse_orthofinder(sample, runs_dir):
    """Parse OrthoFinder novel gene outputs."""
    rows = []
    stage = 8
    stage_name = "Novel genes"
    tool = "OrthoFinder 3.1.5"
    ortho_dir = os.path.join(runs_dir, sample, "07_novel_genes", "orthofinder")
    input_files = os.path.join(runs_dir, sample, "04_gene_prediction", "pyrodigal", "genes.faa")

    # orthofinder.done
    done = os.path.join(ortho_dir, "orthofinder.done")
    exists = os.path.exists(done)
    rows.append(make_row(
        stage, stage_name, tool, input_files,
        "orthofinder.done", exists,
        "", "", "",
        "ok" if exists else "missing",
        get_timestamp(done) if exists else "", ""
    ))

    # find log file
    import glob
    log_pattern = os.path.join(ortho_dir, "input", "OrthoFinder", "Results_*", "Log.txt")
    log_files = glob.glob(log_pattern)

    if log_files:
        log = sorted(log_files)[-1]
        try:
            ts = get_timestamp(log)
            with open(log) as f:
                content = f.read()

            version_m = re.search(r"Started OrthoFinder version ([\d.]+)", content)
            version = version_m.group(1) if version_m else ""

            rows.append(make_row(
                stage, stage_name, tool, input_files,
                "Log.txt", True,
                "orthofinder_version", version, "",
                "ok", ts, ""
            ))
            rows.append(make_row(
                stage, stage_name, tool, input_files,
                "Log.txt", True,
                "run_status", "single_species_only", "",
                "ok", ts,
                "OrthoFinder requires ≥2 species — will rerun with reference proteomes in v2"
            ))

            # check for orthogroups results
            results_pattern = os.path.join(ortho_dir, "input", "OrthoFinder", "Results_*", "Orthogroups", "Orthogroups.tsv")
            result_files = glob.glob(results_pattern)
            if result_files:
                import csv as csv_mod
                with open(result_files[0]) as f:
                    reader = csv_mod.reader(f, delimiter="\t")
                    orthogroups = sum(1 for _ in reader) - 1
                rows.append(make_row(
                    stage, stage_name, tool, input_files,
                    "Orthogroups.tsv", True,
                    "orthogroups", orthogroups, "count",
                    "ok", ts, ""
                ))
            else:
                rows.append(make_row(
                    stage, stage_name, tool, input_files,
                    "Orthogroups.tsv", False,
                    "orthogroups", "N/A", "",
                    "not_run", ts,
                    "requires ≥2 species"
                ))

        except Exception as e:
            rows.append(make_row(
                stage, stage_name, tool, input_files,
                "Log.txt", True,
                "", "", "",
                f"parse_error: {e}",
                get_timestamp(log), ""
            ))
    else:
        rows.append(make_row(
            stage, stage_name, tool, input_files,
            "Log.txt", False,
            "", "", "", "missing", "", ""
        ))

    return rows

def parse_multiqc(sample, runs_dir):
    """Parse MultiQC final report outputs."""
    rows = []
    stage = 9
    stage_name = "Final report"
    tool = "MultiQC 1.35"
    multiqc_dir = os.path.join(runs_dir, "multiqc")
    input_files = "runs/ (all pipeline outputs)"

    # multiqc_report.html — main deliverable
    report = os.path.join(multiqc_dir, "multiqc_report.html")
    exists = os.path.exists(report)
    rows.append(make_row(
        stage, stage_name, tool, input_files,
        "multiqc_report.html", exists,
        "", "", "",
        "ok" if exists else "missing",
        get_timestamp(report) if exists else "",
        "open in browser to view all results"
    ))

    # multiqc_sources.txt — which tools were picked up
    sources = os.path.join(multiqc_dir, "multiqc_data", "multiqc_sources.txt")
    exists = os.path.exists(sources)
    if exists:
        try:
            ts = get_timestamp(sources)
            tools_found = set()
            with open(sources) as f:
                for line in f:
                    if line.startswith("Module") or not line.strip():
                        continue
                    parts = line.strip().split("\t")
                    if parts:
                        tools_found.add(parts[0])

            rows.append(make_row(
                stage, stage_name, tool, input_files,
                "multiqc_sources.txt", True,
                "tools_in_report", len(tools_found), "count",
                "ok", ts, "; ".join(sorted(tools_found))
            ))
        except Exception as e:
            rows.append(make_row(
                stage, stage_name, tool, input_files,
                "multiqc_sources.txt", True,
                "", "", "",
                f"parse_error: {e}",
                get_timestamp(sources), ""
            ))
    else:
        rows.append(make_row(
            stage, stage_name, tool, input_files,
            "multiqc_sources.txt", False,
            "", "", "", "missing", "", ""
        ))

    # existence checks for key data files
    for fname in ["multiqc_general_stats.txt", "multiqc_data.json",
                  "multiqc_quast.txt", "multiqc_checkm2.txt",
                  "multiqc_bakta.txt", "multiqc_busco.txt"]:
        fpath = os.path.join(multiqc_dir, "multiqc_data", fname)
        exists = os.path.exists(fpath)
        rows.append(make_row(
            stage, stage_name, tool, input_files,
            fname, exists,
            "", "", "",
            "ok" if exists else "missing",
            get_timestamp(fpath) if exists else "", ""
        ))

    return rows

FIELDNAMES = [
    "stage_number", "stage_name", "tool", "input_files",
    "output_file", "file_exists", "metric_name", "metric_value",
    "metric_unit", "parse_status", "run_timestamp", "notes"
]


def generate_csv(sample, runs_dir, output_path):
    all_rows = []
    all_rows += parse_flye(sample, runs_dir)
    all_rows += parse_quast(sample, runs_dir)
    all_rows += parse_medaka(sample, runs_dir)
    all_rows += parse_pyrodigal(sample, runs_dir)
    all_rows += parse_bakta(sample, runs_dir)
    all_rows += parse_checkm2(sample, runs_dir)
    all_rows += parse_busco(sample, runs_dir)
    all_rows += parse_taxonomy(sample, runs_dir)
    all_rows += parse_orthofinder(sample, runs_dir)
    all_rows += parse_multiqc(sample, runs_dir)

# More parsers will be added here for each tool

    with open(output_path, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=FIELDNAMES)
        writer.writeheader()
        writer.writerows(all_rows)

    print(f"Written {len(all_rows)} rows to {output_path}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--sample", required=True)
    parser.add_argument("--runs_dir", default="runs/")
    parser.add_argument("--output", required=True)
    args = parser.parse_args()
    generate_csv(args.sample, args.runs_dir, args.output)
