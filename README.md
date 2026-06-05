# Genomics Pipeline

End-to-end comparative genomics pipeline for bacterial isolate genomes using Oxford Nanopore long-read sequencing. Built for the Allen-Vercoe Lab, University of Guelph.

## Project Structure
FILL IN ASAP

## Installation

### Requirements
- Miniconda or Anaconda
- Git

### Setup

Clone the repository:
```bash
git clone https://github.com/rameenjafri16/epic_genome_pipeline.git
cd epic_genome_pipeline
```

Create and activate the base environment:
```bash
conda env create -f environment.yml
conda activate genomics-dashboard
```

## Databases

The following databases must be downloaded separately before running the pipeline:

| Tool | Database size | Notes |
|------|--------------|-------|
| Bakta | ~30GB | Version must match tool version (1.12.0) |
| CheckM2 | ~2GB | Version must match tool version (1.1.0) |
| BUSCO | ~300MB per lineage | Auto-download supported |
| GTDB-Tk | ~60GB | Version must match tool version (2.7.2) |

Database paths are configured in `~/.genomics-dashboard/settings.json` on first run.

## Pipeline Steps

| Step | Tool(s) | Input | Output |
|------|---------|-------|--------|
| Assembly | Flye, Autocycler | reads.fastq.gz | assembly.fasta |
| QC | QUAST | assembly.fasta | quast_report/ |
| Polishing | Medaka | assembly.fasta + reads.fastq.gz | polished.fasta |
| Gene prediction | Pyrodigal | polished.fasta | genes.faa, genes.gff |
| Annotation | Bakta, MetaCerberus, MicrobeAnnotator | polished.fasta | annotation.gbff |
| ANI | FastANI | polished.fasta + references | ani_results.tsv |
| Taxonomy | GTDB-Tk | polished.fasta | taxonomy.tsv |
| Phylogeny | MUSCLE, FastTree2 | ani_results.tsv | tree.nwk |
| Novel genes | OrthoFinder | genes.faa | orthogroups.tsv |
| QC stats | BUSCO, CheckM2 | polished.fasta | busco/, checkm2.tsv |

## Running the Pipeline

Documentation in progress. Pipeline is under active development.

## Cluster Usage (DRAC/NIBI)

- Conda environments should be installed to `/scratch` to avoid inode limits
- Databases should be stored in `/project`
- Pipeline outputs should be written to `/scratch`

## Status

- [x] Project structure
- [x] Conda environments defined
- [ ] Snakemake rules
- [ ] FastAPI backend
- [ ] React frontend
- [ ] Cluster configuration

