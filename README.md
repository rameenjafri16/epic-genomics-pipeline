# PRISM: nanopore isolate-genome pipeline

Snakemake pipeline that takes raw Oxford Nanopore signal (POD5 or FAST5) for bacterial isolates
and produces one HTML report per isolate. It runs on Alliance Canada (Nibi) under Slurm.
Tools run in containers (Apptainer/Singularity) pulled by Snakemake, except MicrobeAnnotator
(conda environment) and GTDB-Tk (a local container, run once per batch).

## Layout

- `pipeline/Snakefile`, `pipeline/rules/*.smk`: the per-isolate workflow
- `pipeline/config/run_config.json`: default settings (every option is described in the file)
- `pipeline/scripts/`: run-level, per-sample and report scripts (see the next section)
- One folder per isolate: `~/scratch/prism_runs/<SAMPLE>/` with `prism_outputs/` and `html/report.html`

## Running a whole sequencing run (raw signal to reports)

1. Write a sample sheet, one barcode per line (CSV with header `barcode,sample`):

        barcode,sample
        barcode08,AF8_e2e

2. Submit the chain. This is the command used for the verified end-to-end test:

        pipeline/scripts/prism_submit_run.sh RUN_DIR SAMPLE_SHEET EXP-NBD104 no filtlong

   Arguments: run folder (the one containing `pod5/` or FAST5), sample sheet, barcoding kit,
   whether to require barcodes at both ends (`no` = either end), read preprocessing (`filtlong`).

3. The driver submits four dependent jobs and prints their IDs:
   1. `rebasecall_demux.sh`: Dorado 0.9.6 SUP basecalling and demultiplexing (GPU, 12 h limit)
   2. `prism_sample_job.sh`: one job per sample, the full per-isolate pipeline (16 CPUs, 128 GB, 24 h)
   3. `run_gtdbtk.sh`: GTDB-Tk for all samples together (16 CPUs, 180 GB), starts when all sample jobs end
   4. `rebuild_reports.sh`: rebuilds each report with the GTDB-Tk result

## Settings and their basis

Basis tags: **tested** = compared against an alternative on our data; **default** = the tool's own
default, not tuned; **chosen** = deliberate choice, reason given, not tested here.

### Basecalling and demultiplexing

| Setting | Value | Basis |
|---|---|---|
| Basecaller | Dorado 0.9.6 | chosen: the version installed on the cluster, which replaces the Nanopore laptop; it reproduced the original read set exactly (see Reproducibility) |
| Model | `dna_r9.4.1_e8_sup@v3.6` (super-accurate) | chosen: matches R9.4.1 flow cells; SUP is the most accurate tier |
| Input signal | POD5 (FAST5 is converted with `pod5 convert fast5`) | chosen |
| Barcoding kit | EXP-NBD104 | chosen: the kit used in the library prep |
| Demux | `dorado demux --kit-name EXP-NBD104 --emit-fastq`, barcode at either end | tested: requiring both ends classified only 4% of reads on the 10 July run |
| Barcode trimming | on (Dorado default; `--no-trim` is not passed) | default, checked in `dorado demux --help` and the demux call |
| Reproducibility | Cluster re-basecall of the 4 July run gave exactly 1,109,511 reads for AF8, identical to the original | tested |

The basecall model is stored in each read's read-group tag; the report reads it from there.

### Read filtering (default for every run)

| Setting | Value | Basis |
|---|---|---|
| Tool | Filtlong 0.2.1 | chosen |
| Minimum read length | 1,000 bp | chosen: removes very short reads, which add little to assembly |
| Minimum mean read quality | Q8 | chosen: removes the worst reads, conservative |
| Target bases | none (no cap) | chosen |

Assembly uses the filtered reads. Medaka polishing uses all reads (`input/seqs.fastq.gz`), not the filtered set.
Read QC (NanoPlot 1.47.1, nanoq 0.10.0, pycoQC 2.5.2) are run on the unfiltered reads (`input/seqs.fastq.gz`).

### Assembly and polishing

Flye and Medaka settings below were checked against the command lines and rules actually used.

| Setting | Value | Basis |
|---|---|---|
| Assembler | Flye 2.9.6 | chosen |
| Read mode | `--nano-hq` | tested: `--nano-raw` assembled AF8 better (117 to 68 contigs) and AF5 worse (4 to 19 contigs), so neither mode is clearly better; kept `--nano-hq`, which all results use. Treat as a documented sensitivity |
| Other Flye options | `--iterations 1`, 8 threads; metagenome mode off | default |
| `--genome-size 5m` | has no effect (Flye uses it only with `--asm-coverage`, which is not set) | default, inert |
| Polisher | Medaka 2.2.2, `medaka_consensus`, one round | chosen |
| Medaka model | `r941_min_sup_g507` | chosen: the only R9.4.1 SUP model; Medaka maps `dna_r9.4.1_e8_sup@v3.3` to it but has no entry for our `@v3.6`, so this is the nearest match, not an exact one |
| Polishing reads | all reads, not the filtered set | chosen |

### Gene prediction and quality control

Values in this table come from `run_config.json` and the rule container tags; they were not individually tested.

| Step | Tool and version | Setting | Basis |
|---|---|---|---|
| Gene prediction | Pyrodigal 3.7.1 | single-genome mode, translation table 11 | default for bacteria |
| Assembly stats | QUAST 5.3.0 | contigs of at least 500 bp | default |
| Completeness and contamination | CheckM2 1.1.0 | flag below 90% complete or above 5% contaminated | default, matches the MIMAG high-quality draft thresholds |
| Gene-set completeness | BUSCO 5.8.3 | `bacteria_odb10`, genome mode | default (a narrower lineage such as `firmicutes_odb10` could be used) |

### Annotation

Bakta, RGI, InterProScan and MetaCerberus were checked against the rules; MicrobeAnnotator against the rule and a successful run.

| Tool | Settings | Basis |
|---|---|---|
| Bakta 1.12.0 | full database v6.0 (2025-02-24); `--skip-pseudo`; no genus or species hint | chosen: `--skip-pseudo` stops indel errors in nanopore assemblies from being called pseudogenes, but it means pseudogenes are not reported. (The `database_type: light` label in the config is cosmetic and unused; the full database is what runs) |
| RGI 6.0.3 | CARD 4.0.1; DIAMOND; `--input_type contig`; `--include_loose`; `--clean` | chosen: loose hits are kept so weak candidates are visible; the report separates Perfect/Strict hits from Loose ones |
| InterProScan 5.59-91.0 | Pfam, Gene3D, TIGRFAM, Coils, ProSite patterns and profiles, SMART, HAMAP; local run (`-dp`, no precalculated lookup); TSV | chosen |
| MetaCerberus 1.4.0 | protein input; HMM e-value 1e-15 | default |
| MicrobeAnnotator 2.0.5 | DIAMOND, `--light` (KOfam and Swiss-Prot only, no RefSeq) | chosen for run time; fewer annotations than the full database. Module-completeness barplot is only produced when at least one module is 80% complete |

eggNOG-mapper and antiSMASH exist in the pipeline but are switched off by default.

### Taxonomy and novel genes

| Step | Tool and settings | Basis |
|---|---|---|
| GTDB-Tk | 2.8.0, `classify_wf`, GTDB release R232; run once per batch of samples (180 GB memory) | chosen: standard genome-based taxonomy; no species-level call for AJ4, AF2, AF4 or AF8 |
| 16S screen and reference choice | vsearch 2.31.0 against SILVA 138.1 at 97% identity; up to 10 NCBI reference genomes downloaded | default (`reference_mode: auto`) |
| ANI | FastANI 1.34; minimum aligned fraction steps down from 0.85 to 0.30 until a hit is found | default. The config value 0.2 is not used, so the cutoff differs between isolates and must be quoted with each ANI |
| Novel genes | OrthoFinder 3.1.5, DIAMOND search, dendroblast, inflation 1.5 | default |
| Run summary | MultiQC 1.35 | default |

## Known limits

- **Resuming old sample folders.** Folders finished before the 2 December config clean-up will re-run Bakta and
  everything after it if resumed (a changed rule parameter). Re-run isolates from scratch for consistent settings.
- **Hard-coded paths.** Scripts and rules contain `/home/rjafri` and `/project/def-cottenie/rjafri` paths; they
  must be changed to run elsewhere. `start.sh` (older launcher) still writes one shared config file.
- **GTDB-Tk is not a Snakemake rule.** The run driver chains `run_gtdbtk.sh` and `rebuild_reports.sh` after the
  sample jobs; running one sample by hand needs those two steps by hand.
- **MicrobeAnnotator** only needs its module table; a missing barplot (no module at least 80% complete) is not a failure.
- **Low-coverage isolates** (a few reads per base, e.g. AJ4, AF2 and AF4 from the 10 July run, about 3 to 7x) assemble
  into fragments. Their reports carry a low-coverage warning and their results are on hold.
- **Documented sensitivities, not optima:** Flye `--nano-hq` vs `--nano-raw` (opposite outcomes on AF8 and AF5), and the
  nearest-match Medaka model for `dna_r9.4.1_e8_sup@v3.6`.

## Running or resuming one sample by hand

Re-running the same command resumes a sample from its last finished step (this is how a failed sample is continued).

    sbatch --account=def-cottenie --cpus-per-task=16 --mem=128G --time=24:00:00 --job-name=prism_SAMPLE \
        --output=$HOME/scratch/prism_runs/slurm_%x_%j.out \
        pipeline/scripts/prism_sample_job.sh SAMPLE DEMUX_DIR BARCODE filtlong

`DEMUX_DIR` is the `demux/` folder written by `rebasecall_demux.sh`; `BARCODE` is e.g. `barcode08`. Afterwards:

    sbatch pipeline/scripts/run_gtdbtk.sh SAMPLE
    sbatch --dependency=afterany:GTDBTK_JOB_ID pipeline/scripts/rebuild_reports.sh SAMPLE
