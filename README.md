# Genomics Pipeline

PRISM is an automated pipeline for bacterial isolate genome assembly, polishing, annotation, and taxonomic classification from Oxford Nanopore long reads. It runs quality control, assembly, annotation, AMR screening, and genome quality assessment in a single command, using containerised, version pinned tools for reproducibility. It layers multiple annotation methods rather than relying on one, giving more complete functional annotation on taxonomically novel isolates than standard single tool pipelines. It is built to run on any bacterial isolate collection.

## Project Structure

```
epic-genomics-pipeline/
├── pipeline/
│   ├── rules/              # Snakemake rule files, one per pipeline stage
│   │   ├── preprocessing.smk
│   │   ├── assembly.smk
│   │   ├── polishing.smk
│   │   ├── gene_prediction.smk
│   │   ├── annotation.smk
│   │   ├── characterisation.smk    # eggNOG, RGI, antiSMASH
│   │   ├── quast.smk
│   │   ├── qc.smk                  # CheckM2, BUSCO
│   │   ├── taxonomy.smk            # vsearch, FastANI
│   │   ├── taxonomy_wip.smk        # GTDB-Tk, MUSCLE, FastTree2 (in development)
│   │   ├── read_taxonomy.smk       # Kraken2, Bracken (optional)
│   │   ├── novel_genes.smk         # OrthoFinder
│   │   └── report.smk              # MultiQC + HTML report
│   └── config/
│       └── run_config.json         # all tool parameters, database paths
└── environment.yml
```

## Installation

### Requirements
- Miniconda or Anaconda
- Git

### Setup

### Setup

Clone the repository:
```bash
git clone -b containers https://github.com/rameenjafri16/epic-genomics-pipeline.git
cd epic-genomics-pipeline
```

Create and activate the orchestration environment (runs Snakemake; individual tools run in their own containers, not this environment):
```bash
conda env create -f environment.yml
conda activate genomics-dashboard
```

# Databases

The following databases must be downloaded separately and their paths set in `pipeline/config/run_config.json` before running the pipeline:

| Tool | Database | Approx. size | Notes |
|------|----------|--------------|-------|
| Bakta | Bakta DB v6.0 | ~30GB (full) / smaller (light) | Version must match tool version (1.12.0) |
| CheckM2 | CheckM2 DB | ~2GB | Version must match tool version (1.1.0) |
| BUSCO | lineage dataset (e.g. `bacteria_odb10`) | ~300MB per lineage | Auto-download supported |
| MetaCerberus | MetaCerberus HMM DBs | varies | |
| MicrobeAnnotator | KOfam + Swissprot (+ RefSeq if not light mode) | varies | |
| eggNOG-mapper | eggNOG DB | varies | |
| RGI | CARD DB | ~1GB | |
| vsearch (taxonomy) | SILVA 138.1 SSU NR99 | ~1GB | |
| Kraken2 (optional) | Kraken2 standard/custom DB | ~8GB+ | Only needed with `--read-taxonomy` |


## Pipeline Steps

**Core pipeline (production):**

| Step | Tool(s) | Input | Output |
|------|---------|-------|--------|
| Read QC | NanoQ, NanoPlot | reads.fastq.gz | QC stats, plots |
| Preprocessing (optional) | Porechop, Filtlong | reads.fastq.gz | trimmed/filtered reads |
| Assembly | Flye (default), Autocycler | reads.fastq.gz | assembly.fasta |
| Assembly QC | QUAST | assembly.fasta | quast_report/ |
| Polishing | Medaka | assembly.fasta + reads.fastq.gz | polished.fasta |
| Gene prediction | Pyrodigal | polished.fasta | genes.faa, genes.gff |
| Annotation | Bakta (default), MetaCerberus, MicrobeAnnotator | polished.fasta | annotation.gbff, annotation.gff3 |
| Characterisation (optional add-ons) | eggNOG-mapper, RGI/CARD, antiSMASH | polished.fasta / genes.faa | functional/AMR/BGC annotations |
| Taxonomy | vsearch (16S vs. SILVA), FastANI | polished.fasta | taxonomy_hit.tsv, ani_results.tsv |
| Read-level taxonomy (optional) | Kraken2, Bracken | reads.fastq.gz | read_taxonomy report |
| Novel gene detection | OrthoFinder | genes.faa | orthogroups.tsv |
| Genome QC | BUSCO, CheckM2 | polished.fasta | busco/, checkm2.tsv |
| Report | MultiQC + custom HTML report | all above outputs | report.html |

## Running the Pipeline

```bash
prism [options]

Options:
  --assembler       flye (default) or autocycler
  --annotator       bakta (default), metacerberus, or microbeannotator
  --eggnog          Enable eggNOG-mapper functional annotation
  --rgi             Enable RGI/CARD AMR gene detection
  --antismash       Enable antiSMASH biosynthetic gene cluster detection
  --busco           Enable BUSCO genome completeness assessment
  --read-taxonomy   Enable Kraken2/Bracken read-level taxonomy
  --cores <n>       Number of CPU cores (default: 4)
  --dry-run         Show all jobs that would run without executing them

Examples:
  prism --cores 16
  prism --assembler autocycler --cores 16
  prism --annotator metacerberus --eggnog --rgi --cores 16
  prism --dry-run
```

First time setup:
1. Edit `pipeline/config/run_config.json` — set all database paths
2. Place reads at `input/seqs.fastq.gz` inside your isolate directory
3. Run `prism --dry-run` to confirm everything looks clean
4. Run `prism --cores 16`

enjoy!
