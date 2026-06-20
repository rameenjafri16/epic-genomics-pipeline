#!/bin/bash

# ============================================================
# PRISM — Pipeline for Rapid Isolate Sequencing and
#          Microbial characterisation
# v1.0 | Allen-Vercoe Lab | University of Guelph
# ============================================================

# Colour codes
RED='\033[0;31m'
ORANGE='\033[0;33m'
YELLOW='\033[1;33m'
GREEN='\033[0;32m'
BLUE='\033[0;34m'
PURPLE='\033[0;35m'
WHITE='\033[1;37m'
BOLD='\033[1m'
DIM='\033[2m'
NC='\033[0m'

# Default values
ASSEMBLER="flye"
ANNOTATOR="bakta"
TAXONOMY="fastani"
CORES=4
ENTRY="assembly"
DRYRUN=""
BUSCO=false
CANU=false

slow_print() {
    local text="$1"
    local delay="${2:-0.03}"
    for ((i=0; i<${#text}; i++)); do
        echo -n "${text:$i:1}"
        sleep $delay
    done
    echo ""
}

print_logo() {
    echo ""
    slow_print "          Welcome to PRISM 🔬" 0.04
    echo ""
    sleep 0.2
    echo -e "${WHITE}          ██████╗ ██████╗ ██╗ ██████╗ ███╗   ███╗${NC}"; sleep 0.08
    echo -e "${WHITE}          ██╔══██╗██╔══██╗██║██╔════╝ ████╗ ████║${NC}"; sleep 0.08
    echo -e "${WHITE}          ██████╔╝██████╔╝██║╚█████╗  ██╔████╔██║${NC}"; sleep 0.08
    echo -e "${WHITE}          ██╔═══╝ ██╔══██╗██║ ╚═══██╗ ██║╚██╔╝██║${NC}"; sleep 0.08
    echo -e "${WHITE}          ██║     ██║  ██║██║██████╔╝ ██║ ╚═╝ ██║${NC}"; sleep 0.08
    echo -e "${WHITE}          ╚═╝     ╚═╝  ╚═╝╚═╝╚═════╝  ╚═╝     ╚═╝${NC}"
    echo ""
    sleep 0.2
    echo -e "          ${RED}·  ·  ·  ·  ·  ·  ·  ·  ·  ·  ·  ·  ·${NC}  assembly"; sleep 0.08
    echo -e "          ${ORANGE}  ·  ·  ·  ·  ·  ·  ·  ·  ·  ·  ·  · ${NC}  annotation"; sleep 0.08
    echo -e "          ${YELLOW}    ·  ·  ·  ·  ·  ·  ·  ·  ·  ·  ·   ${NC}  gene prediction"; sleep 0.08
    echo -e "          ${GREEN}      ·  ·  ·  ·  ·  ·  ·  ·  ·  ·     ${NC}  taxonomy"; sleep 0.08
    echo -e "          ${BLUE}        ·  ·  ·  ·  ·  ·  ·  ·  ·       ${NC}  novel genes"; sleep 0.08
    echo -e "          ${PURPLE}          ·  ·  ·  ·  ·  ·  ·  ·         ${NC}  quality assessment"
    echo ""
    sleep 0.15
    echo -e "          ${DIM}──────────────────────────────────────────────────${NC}"
    slow_print "          Pipeline for Rapid Isolate Sequencing and Microbial characterisation" 0.02
    echo -e "          ${DIM}v1.0  ·  Made by Rameen for you  ·  University of Guelph${NC}"
    echo -e "          ${DIM}──────────────────────────────────────────────────${NC}"
    echo ""
}

print_receipt() {
    # Discover samples
    SAMPLE_LIST=$(find runs -name "reads.fastq.gz" 2>/dev/null | sed 's|runs/||;s|/input/reads.fastq.gz||' | sort)
    SAMPLE_COUNT=$(echo "$SAMPLE_LIST" | grep -c . 2>/dev/null || echo 0)

    # Assembler description
    case $ASSEMBLER in
        flye)        ASSEMBLER_DESC="fast, reliable, great for most isolates";;
        autocycler)  ASSEMBLER_DESC="consensus assembler — slower but higher accuracy";;
    esac

    # Annotator description
    case $ANNOTATOR in
        bakta)              ANNOTATOR_DESC="comprehensive bacterial genome annotation";;
        metacerberus)       ANNOTATOR_DESC="HMM-based, better for novel/understudied organisms";;
        microbeannotator)   ANNOTATOR_DESC="deep metabolic pathway reconstruction";;
    esac

    # Taxonomy description
    case $TAXONOMY in
        fastani)    TAXONOMY_DESC="species-level identity via ANI";;
        gtdbtk)     TAXONOMY_DESC="GTDB standardised taxonomy classification";;
        both)       TAXONOMY_DESC="FastANI + GTDB-Tk for cross-validated taxonomy";;
    esac

    slow_print "  All excellent choices! Here's your receipt:" 0.03
    echo -e "  ${DIM}──────────────────────────────────────────────────────────────${NC}"
    echo ""
    echo -e "  ${BOLD}Samples found:${NC} $SAMPLE_COUNT"
    for s in $SAMPLE_LIST; do
        echo -e "    →  $s"
    done
    echo ""
    echo -e "  ${BOLD}Pipeline steps:${NC}"
    echo -e "    ${WHITE}[1]${NC}  Assembly          ${GREEN}$(printf '%-12s' $ASSEMBLER)${NC}  $ASSEMBLER_DESC"; sleep 0.05
    echo -e "    ${WHITE}[2]${NC}  QC on assembly    ${GREEN}QUAST       ${NC}  assembly statistics and contig metrics"; sleep 0.05
    echo -e "    ${WHITE}[3]${NC}  Polishing         ${GREEN}Medaka      ${NC}  error correction using raw reads"; sleep 0.05
    echo -e "    ${WHITE}[4]${NC}  Gene prediction   ${GREEN}Pyrodigal   ${NC}  fast, accurate ORF prediction"; sleep 0.05
    echo -e "    ${WHITE}[5]${NC}  Annotation        ${GREEN}$(printf '%-12s' $ANNOTATOR)${NC}  $ANNOTATOR_DESC"; sleep 0.05
    echo -e "    ${WHITE}[6]${NC}  Quality assess    ${GREEN}CheckM2     ${NC}  completeness and contamination scoring"; sleep 0.05
    echo -e "    ${WHITE}[7]${NC}  Novel genes       ${GREEN}OrthoFinder ${NC}  orthogroup inference and novel gene detection"; sleep 0.05
    echo -e "    ${WHITE}[8]${NC}  Taxonomy          ${GREEN}$(printf '%-12s' $TAXONOMY)${NC}  $TAXONOMY_DESC"; sleep 0.05
    echo -e "                           ${GREEN}vsearch     ${NC}  16S rRNA taxonomy assignment"; sleep 0.05
    echo -e "                           ${GREEN}MUSCLE      ${NC}  multiple sequence alignment"; sleep 0.05
    echo -e "                           ${GREEN}FastTree2   ${NC}  maximum likelihood phylogenetic tree"; sleep 0.05
    echo -e "    ${WHITE}[9]${NC}  Final report      ${GREEN}MultiQC     ${NC}  everything in one HTML file"
    echo ""
    echo -e "  ${BOLD}Settings:${NC}"
    echo -e "    Cores:        $CORES"
    if [ "$BUSCO" = "true" ]; then
        echo -e "    BUSCO:        ${GREEN}enabled${NC}"
    else
        echo -e "    BUSCO:        ${DIM}disabled  (enable with --busco on Linux/cluster)${NC}"
    fi
    if [ "$CANU" = "true" ]; then
        echo -e "    Canu:         ${GREEN}enabled${NC}"
    else
        echo -e "    Canu:         ${DIM}disabled  (enable with --canu on cluster)${NC}"
    fi
    if [ -n "$DRYRUN" ]; then
        echo -e "    Mode:         ${YELLOW}DRY RUN — no jobs will execute${NC}"
    fi
    echo ""
    echo -e "  ${BOLD}Outputs will land here:${NC}"
    for s in $SAMPLE_LIST; do
        echo -e "    Assembly        →  runs/$s/01_assembly/$ASSEMBLER/"
        echo -e "    Polished genome →  runs/$s/03_polishing/medaka/"
        echo -e "    Annotation      →  runs/$s/05_annotation/$ANNOTATOR/"
        echo -e "    QC report       →  runs/$s/06_qc/checkm2/"
        echo -e "    Taxonomy        →  runs/$s/08_taxonomy/"
    done
    echo -e "    Final report    →  runs/multiqc/multiqc_report.html"
    echo ""
    slow_print "  Starting pipeline... this may take a while. Go get a coffee. ☕" 0.02
    echo -e "  ${DIM}──────────────────────────────────────────────────────────────${NC}"
    echo ""
}

print_completion() {
    echo ""
    echo -e "  ${DIM}──────────────────────────────────────────────────────────────${NC}"
    slow_print "  All done! PRISM finished successfully." 0.03
    echo ""
    echo -e "  Your results are in:  ${BOLD}runs/${NC}"
    echo -e "  Final report:         ${BOLD}runs/multiqc/multiqc_report.html${NC}"
    echo ""
    slow_print "  Open the report in your browser to see everything in one place." 0.02
    echo -e "  ${DIM}──────────────────────────────────────────────────────────────${NC}"
    echo ""
}

print_help() {
    print_logo
    echo -e "  ${BOLD}Usage:${NC} ./start.sh [options]"
    echo ""
    slow_print "  PRISM takes your raw Nanopore reads and produces a complete, annotated," 0.02
    slow_print "  taxonomically classified, publication-ready genome. Place reads at" 0.02
    slow_print "  runs/{sample_name}/input/reads.fastq.gz before running. Enjoy!" 0.02
    echo ""
    echo -e "  ${BOLD}Options:${NC}"
    echo ""
    echo -e "  ${WHITE}--assembler${NC}   flye (default) or autocycler"
    echo ""
    echo -e "    ${GREEN}flye${NC}          Fast, memory-efficient, and battle-tested for bacterial"
    echo -e "                  isolates. Best choice for most users. Produces a single"
    echo -e "                  assembly from all your reads."
    echo -e "                  ${GREEN}Pro:${NC} fast, simple, works great on most genomes."
    echo -e "                  ${RED}Con:${NC} single assembler — no consensus validation."
    echo ""
    echo -e "    ${GREEN}autocycler${NC}    Runs Flye, Raven, and Miniasm independently on subsampled"
    echo -e "                  read sets, then reconciles them into a single high-confidence"
    echo -e "                  consensus assembly."
    echo -e "                  ${GREEN}Pro:${NC} higher accuracy, catches assembler-specific errors."
    echo -e "                  ${RED}Con:${NC} significantly slower — best suited for cluster use."
    echo ""
    echo -e "  ${WHITE}--annotator${NC}   bakta (default), metacerberus, or microbeannotator"
    echo ""
    echo -e "    ${GREEN}bakta${NC}         Fast, standardised bacterial annotation. Produces GenBank,"
    echo -e "                  GFF3, TSV, and a circular genome plot."
    echo -e "                  ${GREEN}Pro:${NC} fast, widely used, excellent for known organisms."
    echo -e "                  ${RED}Con:${NC} misses novel functions with no database match."
    echo ""
    echo -e "    ${GREEN}metacerberus${NC}  HMM-based annotation focused on metabolic function."
    echo -e "                  Better at detecting function in novel/understudied organisms."
    echo -e "                  ${GREEN}Pro:${NC} deeper functional insight for novel organisms."
    echo -e "                  ${RED}Con:${NC} slower, less standardised output format."
    echo ""
    echo -e "    ${GREEN}microbeannotator${NC}  Integrates KEGG, MetaCyc, and Pfam into a"
    echo -e "                  comprehensive metabolic reconstruction."
    echo -e "                  ${GREEN}Pro:${NC} most complete metabolic pathway coverage."
    echo -e "                  ${RED}Con:${NC} slowest option, requires large databases."
    echo ""
    echo -e "  ${WHITE}--taxonomy${NC}    fastani (default), gtdbtk, or both"
    echo ""
    echo -e "    ${GREEN}fastani${NC}       Average Nucleotide Identity against reference genomes"
    echo -e "                  auto-downloaded based on 16S vsearch hit."
    echo -e "                  ${GREEN}Pro:${NC} fast, intuitive species-level identification."
    echo -e "                  ${RED}Con:${NC} limited to species with reference genomes in NCBI."
    echo ""
    echo -e "    ${GREEN}gtdbtk${NC}        Genome Taxonomy Database toolkit. Standardised taxonomy"
    echo -e "                  using GTDB rather than NCBI classification."
    echo -e "                  ${GREEN}Pro:${NC} consistent taxonomy, better for novel lineages."
    echo -e "                  ${RED}Con:${NC} slow, requires a 60GB database."
    echo ""
    echo -e "    ${GREEN}both${NC}          Runs FastANI and GTDB-Tk for cross-validated taxonomy."
    echo -e "                  ${GREEN}Pro:${NC} most complete — gives both NCBI and GTDB calls."
    echo -e "                  ${RED}Con:${NC} slowest taxonomy option."
    echo ""
    echo -e "  ${WHITE}--cores${NC}       Number of CPU cores (default: 4)"
    echo ""
    echo -e "  ${WHITE}--entry${NC}       Start from a specific step (default: assembly)"
    echo -e "                  Options: assembly, polishing, annotation, taxonomy"
    echo -e "                  Useful for rerunning from a specific point after failure."
    echo ""
    echo -e "  ${WHITE}--busco${NC}       Enable BUSCO genome completeness assessment."
    echo -e "                  ${RED}Disabled by default${NC} — not compatible with ARM Mac."
    echo -e "                  Enable on Linux or DRAC cluster."
    echo ""
    echo -e "  ${WHITE}--canu${NC}        Enable Canu as a fourth assembler in Autocycler."
    echo -e "                  ${RED}Disabled by default${NC} — very slow on local machines."
    echo -e "                  Enable on cluster with many cores and time."
    echo ""
    echo -e "  ${WHITE}--dry-run${NC}     Show all jobs that would run without executing them."
    echo -e "                  ${YELLOW}Always run this first to sanity check your settings.${NC}"
    echo ""
    echo -e "  ${WHITE}--help${NC}        Show this message."
    echo ""
    echo -e "  ${BOLD}Examples:${NC}"
    echo -e "    ./start.sh"
    echo -e "    ./start.sh --assembler autocycler --cores 16"
    echo -e "    ./start.sh --annotator metacerberus --taxonomy both"
    echo -e "    ./start.sh --busco --canu --cores 32"
    echo -e "    ./start.sh --dry-run"
    echo ""
    echo -e "  ${BOLD}First time? Here's how to get set up:${NC}"
    echo -e "    1. Edit ${BOLD}pipeline/config/run_config.json${NC} — set all database paths"
    echo -e "    2. Place reads at ${BOLD}runs/{sample_name}/input/reads.fastq.gz${NC}"
    echo -e "    3. Run ${BOLD}./start.sh --dry-run${NC} to confirm everything looks right"
    echo -e "    4. Run ${BOLD}./start.sh${NC}"
    slow_print "    5. Walk away and let PRISM do its magic!" 0.03
    echo ""
}

# Parse arguments
while [[ $# -gt 0 ]]; do
    case $1 in
        --assembler)    ASSEMBLER="$2"; shift 2;;
        --annotator)    ANNOTATOR="$2"; shift 2;;
        --taxonomy)     TAXONOMY="$2"; shift 2;;
        --cores)        CORES="$2"; shift 2;;
        --entry)        ENTRY="$2"; shift 2;;
        --dry-run)      DRYRUN="-n -p"; shift;;
        --busco)        BUSCO=true; shift;;
        --canu)         CANU=true; shift;;
        --help)         print_help; exit 0;;
        *)              echo -e "  ${RED}Unknown argument: $1${NC}"; echo "  Run ./start.sh --help for usage"; exit 1;;
    esac
done

# Print logo and receipt
print_logo
print_receipt

# Write runtime config
python3 -c "
import json
with open('pipeline/config/run_config.json') as f:
    config = json.load(f)
config['global']['assembler'] = '$ASSEMBLER'
config['global']['annotator'] = '$ANNOTATOR'
config['global']['taxonomy_tool'] = '$TAXONOMY'
config['global']['entry_point'] = '$ENTRY'
config['global']['run_busco'] = True if '$BUSCO' == 'true' else False
config['autocycler']['use_canu'] = True if '$CANU' == 'true' else False
with open('pipeline/config/run_config_runtime.json', 'w') as f:
    json.dump(config, f, indent=4)
"

# Run Snakemake
mkdir -p logs
snakemake \
    --use-conda \
    --conda-frontend conda \
    -s pipeline/Snakefile \
    --configfile pipeline/config/run_config_runtime.json \
    --cores $CORES \
    --rerun-incomplete \
    --keep-going \
    $DRYRUN \
    2>&1 | tee logs/prism_$(date +%Y%m%d_%H%M%S).log

# Print completion message if not a dry run
if [ -z "$DRYRUN" ]; then
    print_completion
fi
