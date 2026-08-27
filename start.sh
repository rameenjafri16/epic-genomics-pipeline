#!/bin/bash

# ============================================================
# PRISM — Pipeline for Rapid Isolate Sequencing and Microbial characterisation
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

# Pipeline location — set PRISM_HOME to override
PRISM_HOME="${PRISM_HOME:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}"

# Default values
PREPROCESS=""
ASSEMBLER="flye"
ANNOTATOR="bakta"
TAXONOMY="fastani"
CORES=4
ENTRY="assembly"
DRYRUN=""
BUSCO=false
EGGNOG=false
RGI=false
ANTISMASH=false
INTERPROSCAN=false
CANU=false
READ_TAXONOMY=false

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
    slow_print "Welcome to PRISM 🔬" 0.04
    echo ""
    sleep 0.2
    echo -e "${WHITE}██████╗ ██████╗ ██╗ ██████╗ ███╗   ███╗${NC}"
    #sleep 0.15
    echo -e "${WHITE}██╔══██╗██╔══██╗██║██╔════╝ ████╗ ████║${NC}"
    #sleep 0.15
    echo -e "${WHITE}██████╔╝██████╔╝██║╚█████╗  ██╔████╔██║${NC}"
    #sleep 0.15
    echo -e "${WHITE}██╔═══╝ ██╔══██╗██║ ╚═══██╗ ██║╚██╔╝██║${NC}"
    #sleep 0.15
    echo -e "${WHITE}██║     ██║  ██║██║██████╔╝ ██║ ╚═╝ ██║${NC}"
    #sleep 0.15
    echo -e "${WHITE}╚═╝     ╚═╝  ╚═╝╚═╝╚═════╝  ╚═╝     ╚═╝${NC}"
    echo ""
    sleep 0.2
    echo -e " ${RED}·  ·  ·  ·  ·  ·  ·  ·  ·  ·  ·  ·  ·${NC}  assembly"
    sleep 0.05
    echo -e " ${ORANGE}  ·  ·  ·  ·  ·  ·  ·  ·  ·  ·  ·  · ${NC}  annotation"
    sleep 0.05
    echo -e " ${YELLOW}    ·  ·  ·  ·  ·  ·  ·  ·  ·  ·  ·   ${NC}  gene prediction"
    sleep 0.05
    echo -e " ${GREEN}      ·  ·  ·  ·  ·  ·  ·  ·  ·  ·     ${NC}  taxonomy"
    sleep 0.05
    echo -e " ${BLUE}        ·  ·  ·  ·  ·  ·  ·  ·  ·       ${NC}  novel genes"
    sleep 0.05
    echo -e " ${PURPLE}          ·  ·  ·  ·  ·  ·  ·  ·         ${NC}  quality assessment"
    echo ""
    sleep 0.15
    #slow_print "          Pipeline for Rapid Isolate Sequencing and Microbial characterisation" 0.01
    echo -e " Pipeline for Rapid Isolate Sequencing and Microbial characterisation"
    echo -e " ${DIM}v1.0  ·  Made by Rameen for you  ·  University of Guelph${NC}"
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
    if [ "$READ_TAXONOMY" = "true" ]; then
        echo -e "    ${WHITE}[0]${NC}  Read taxonomy     ${GREEN}Kraken2+Bracken${NC}  read-level classification and abundance"; sleep 0.05
    fi
    if [ "$PREPROCESS" != "none" ] && [ -n "$PREPROCESS" ]; then
        echo -e "    ${WHITE}[0b]${NC} Preprocessing     ${GREEN}NanoQ+PycoQC${NC}  read QC (always)"; sleep 0.05
        if [ "$PREPROCESS" = "porechop" ] || [ "$PREPROCESS" = "both" ]; then
            echo -e "                           ${GREEN}Porechop    ${NC}  adapter trimming"; sleep 0.05
        fi
        if [ "$PREPROCESS" = "filtlong" ] || [ "$PREPROCESS" = "both" ]; then
            echo -e "                           ${GREEN}Filtlong    ${NC}  quality/length filtering"; sleep 0.05
        fi
    else
        echo -e "    ${WHITE}[0b]${NC} Preprocessing     ${GREEN}NanoQ+PycoQC${NC}  read QC (always, no cleaning)"; sleep 0.05
    fi
    echo -e "    ${WHITE}[1]${NC}  Assembly          ${GREEN}$(printf '%-12s' $ASSEMBLER)${NC}  $ASSEMBLER_DESC"; sleep 0.05
    echo -e "    ${WHITE}[2]${NC}  QC on assembly    ${GREEN}QUAST       ${NC}  assembly statistics and contig metrics"; sleep 0.05
    echo -e "    ${WHITE}[3]${NC}  Polishing         ${GREEN}Medaka      ${NC}  error correction using raw reads"; sleep 0.05
    echo -e "    ${WHITE}[4]${NC}  Gene prediction   ${GREEN}Pyrodigal   ${NC}  fast, accurate ORF prediction"; sleep 0.05
    echo -e "    ${WHITE}[5]${NC}  Annotation        ${GREEN}$(printf '%-12s' $ANNOTATOR)${NC}  $ANNOTATOR_DESC"; sleep 0.05
    echo -e "                           ${GREEN}MetaCerberus${NC}  HMM-based KEGG functional annotation"; sleep 0.05
    echo -e "                           ${GREEN}MicrobeAnnotator${NC}  metabolic pathway reconstruction"; sleep 0.05
    if [ "$EGGNOG" = "true" ]; then echo -e "                           ${GREEN}eggNOG      ${NC}  COG categories, GO terms, KEGG KO"; sleep 0.05; fi
    if [ "$RGI" = "true" ]; then echo -e "                           ${GREEN}RGI/CARD    ${NC}  antimicrobial resistance genes"; sleep 0.05; fi
    if [ "$ANTISMASH" = "true" ]; then echo -e "                           ${GREEN}antiSMASH   ${NC}  biosynthetic gene clusters"; sleep 0.05; fi
    echo -e "    ${WHITE}[6]${NC}  Quality assess    ${GREEN}CheckM2     ${NC}  completeness and contamination scoring"; sleep 0.05
    echo -e "    ${WHITE}[7]${NC}  Novel genes       ${GREEN}OrthoFinder ${NC}  orthogroup inference and novel gene detection"; sleep 0.05
    echo -e "    ${WHITE}[8]${NC}  Taxonomy          ${GREEN}$(printf '%-12s' $TAXONOMY)${NC}  $TAXONOMY_DESC"; sleep 0.05
    echo -e "                           ${GREEN}vsearch     ${NC}  16S rRNA taxonomy assignment"; sleep 0.05
    echo -e "    ${WHITE}[9]${NC}  Final report      ${GREEN}MultiQC     ${NC}  everything in one HTML file"
    echo ""
    echo -e "  ${BOLD}Settings:${NC}"
    echo -e "    Cores:        $CORES"
    if [ "$BUSCO" = "true" ]; then
        echo -e "    BUSCO:        ${GREEN}enabled${NC}"
    else
        echo -e "    BUSCO:        ${DIM}disabled  (enable with --busco on Linux/cluster)${NC}"
    fi
    if [ "$EGGNOG" = "true" ]; then
        echo -e "    eggNOG:       ${GREEN}enabled${NC}"
    else
        echo -e "    eggNOG:       ${DIM}disabled  (enable with --eggnog)${NC}"
    fi
    if [ "$RGI" = "true" ]; then
        echo -e "    RGI/CARD:     ${GREEN}enabled${NC}"
    else
        echo -e "    RGI/CARD:     ${DIM}disabled  (enable with --rgi)${NC}"
    fi
    if [ "$ANTISMASH" = "true" ]; then
        echo -e "    antiSMASH:    ${GREEN}enabled${NC}"
    else
        echo -e "    antiSMASH:    ${DIM}disabled  (enable with --antismash)${NC}"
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
        echo -e "    Assembly        →  prism_outputs/01_assembly/$ASSEMBLER/"
        echo -e "    Polished genome →  prism_outputs/03_polishing/medaka/"
        echo -e "    Annotation      →  prism_outputs/05_annotation/$ANNOTATOR/"
        echo -e "    QC report       →  prism_outputs/06_qc/checkm2/"
        echo -e "    Taxonomy        →  prism_outputs/08_taxonomy/"
        if [ "$READ_TAXONOMY" = "true" ]; then
            echo -e "    Read taxonomy   →  prism_outputs/00_read_taxonomy/"
        fi
    done
    echo -e "    Final report    →  prism_outputs/multiqc/multiqc_report.html"
    echo ""
    slow_print "  Starting pipeline... this may take a while. Go get a coffee. ☕" 0.02
    echo -e "  ${DIM}──────────────────────────────────────────────────────────────${NC}"
    echo ""
}

print_completion() {
    echo ""
    echo -e "  ${DIM}──────────────────────────────────────────────────────────────${NC}"
    echo -e "  ${GREEN}${BOLD}All done! 🎉  PRISM finished successfully.${NC}"
    echo ""
    echo -e "  Your results are in:  ${BOLD}runs/${NC}"
    echo -e "  Final report:         ${BOLD}prism_outputs/multiqc/multiqc_report.html${NC}"
    echo ""
    echo -e "  Open the report in your browser to see everything in one place."
    echo -e "  ${DIM}──────────────────────────────────────────────────────────────${NC}"
    echo ""
}

print_help() {
    print_logo
    sleep 0.1
    echo -e "  ${BOLD}Usage:${NC} prism [options]"; sleep 0.03
    echo ""; sleep 0.03
    echo -e "  PRISM takes your raw Nanopore reads and produces a complete, annotated,"; sleep 0.03
    echo -e "  taxonomically classified genome — in a single command."; sleep 0.03
    echo -e "  Place reads at ${BOLD}prism_outputs/input/seqs.fastq.gz${NC} before running."; sleep 0.03
    echo ""; sleep 0.03
    echo -e "  ${BOLD}Options:${NC}"; sleep 0.03
    echo ""; sleep 0.03
    echo -e "  ${WHITE}--assembler${NC}     flye (default) or autocycler"; sleep 0.03
    echo ""; sleep 0.03
    echo -e "    ${GREEN}flye${NC}          Fast, memory-efficient, battle-tested for bacterial isolates."; sleep 0.03
    echo -e "                  ${GREEN}Pro:${NC} fast, simple, works great on most genomes."; sleep 0.03
    echo -e "                  ${RED}Con:${NC} single assembler — no consensus validation."; sleep 0.03
    echo ""; sleep 0.03
    echo -e "    ${GREEN}autocycler${NC}    Runs Flye, Raven, and Miniasm independently then reconciles into"; sleep 0.03
    echo -e "                  a single high-confidence consensus assembly."; sleep 0.03
    echo -e "                  ${GREEN}Pro:${NC} higher accuracy, catches assembler-specific errors."; sleep 0.03
    echo -e "                  ${RED}Con:${NC} significantly slower — best suited for cluster use."; sleep 0.03
    echo ""; sleep 0.03
    echo -e "  ${WHITE}--annotator${NC}     bakta (default), metacerberus, or microbeannotator"; sleep 0.03
    echo ""; sleep 0.03
    echo -e "    ${GREEN}bakta${NC}         Standardised bacterial annotation. Full database v6.0."; sleep 0.03
    echo -e "                  ${GREEN}Pro:${NC} fast, widely used, excellent for known organisms."; sleep 0.03
    echo -e "                  ${RED}Con:${NC} misses novel functions with no database match."; sleep 0.03
    echo ""; sleep 0.03
    echo -e "    ${GREEN}metacerberus${NC}  HMM-based KEGG annotation. Better for novel/understudied organisms."; sleep 0.03
    echo -e "                  ${GREEN}Pro:${NC} deeper functional insight, catches distant homologs."; sleep 0.03
    echo -e "                  ${RED}Con:${NC} slower, less standardised output format."; sleep 0.03
    echo ""; sleep 0.03
    echo -e "    ${GREEN}microbeannotator${NC}  KEGG metabolic pathway reconstruction from protein sequences."; sleep 0.03
    echo -e "                  ${GREEN}Pro:${NC} most complete metabolic pathway coverage."; sleep 0.03
    echo -e "                  ${RED}Con:${NC} slowest option, requires large databases."; sleep 0.03
    echo ""; sleep 0.03
    echo -e "    ${DIM}Optional characterisation add-ons:${NC}"; sleep 0.03
    echo -e "    ${GREEN}--eggnog${NC}      COG categories, GO terms, KEGG KO via eggNOG-mapper."; sleep 0.03
    echo -e "    ${GREEN}--rgi${NC}         AMR gene detection via RGI/CARD database."; sleep 0.03
    echo -e "    ${GREEN}--antismash${NC}   Biosynthetic gene cluster detection via antiSMASH."; sleep 0.03
    echo -e "    ${GREEN}--interproscan${NC} Protein domain annotation via InterProScan (Pfam, Gene3D, TIGRFAM, HAMAP, SMART)."; sleep 0.03
    echo ""; sleep 0.03
    echo -e "  ${WHITE}--taxonomy${NC}      fastani (default)"; sleep 0.03
    echo ""; sleep 0.03
    echo -e "    ${GREEN}fastani${NC}       Average Nucleotide Identity vs NCBI reference genomes."; sleep 0.03
    echo -e "                  ${GREEN}Pro:${NC} fast, intuitive species-level identification."; sleep 0.03
    echo -e "                  ${RED}Con:${NC} limited to species with reference genomes in NCBI."; sleep 0.03
    echo ""; sleep 0.03
    echo -e "  ${WHITE}--read-taxonomy${NC} Enable read-level taxonomy before assembly."; sleep 0.03
    echo -e "                  Runs Kraken2 and Bracken on raw reads."; sleep 0.03
    echo -e "                  ${GREEN}Pro:${NC} catches contamination before assembly."; sleep 0.03
    echo -e "                  ${RED}Con:${NC} requires a large Kraken2 database (~8GB)."; sleep 0.03
    echo ""; sleep 0.03
    echo -e "  ${WHITE}--busco${NC}         Enable BUSCO genome completeness assessment."; sleep 0.03
    echo -e "                  ${RED}Disabled by default${NC} — not compatible with ARM Mac."; sleep 0.03
    echo ""; sleep 0.03
    echo -e "  ${WHITE}--cores${NC}         Number of CPU cores (default: 4)"; sleep 0.03
    echo ""; sleep 0.03
    echo -e "  ${WHITE}--dry-run${NC}       Show all jobs that would run without executing them."; sleep 0.03
    echo -e "                  ${YELLOW}Always run this first to sanity check your settings!${NC}"; sleep 0.03
    echo ""; sleep 0.03
    echo -e "  ${WHITE}--help${NC}          Show this message."; sleep 0.03
    echo ""; sleep 0.03
    echo -e "  ${BOLD}Examples:${NC}"; sleep 0.03
    echo -e "    prism"; sleep 0.03
    echo -e "    prism --assembler autocycler --cores 16"; sleep 0.03
    echo -e "    prism --annotator metacerberus --taxonomy fastani"; sleep 0.03
    echo -e "    prism --eggnog --rgi --antismash --cores 16"; sleep 0.03
    echo -e "    prism --busco --cores 32"; sleep 0.03
    echo -e "    prism --dry-run"; sleep 0.03
    echo ""; sleep 0.03
    echo -e "  ${BOLD}First time? Here's how to get set up:${NC}"; sleep 0.03
    echo -e "    1. Edit ${BOLD}\$PRISM_HOME/pipeline/config/run_config.json${NC} — set all database paths"; sleep 0.03
    echo -e "    2. Place reads at ${BOLD}input/seqs.fastq.gz${NC} inside your isolate directory"; sleep 0.03
    echo -e "    3. Run ${BOLD}prism --dry-run${NC} to confirm everything looks clean"; sleep 0.03
    echo -e "    4. Run ${BOLD}prism --cores 16${NC}"; sleep 0.03
    echo -e "    5. Walk away and let PRISM do its magic! 🔬"; sleep 0.03
    echo ""
}

# Parse arguments
while [[ $# -gt 0 ]]; do
    case $1 in
        --preprocess)   PREPROCESS="${2}"; shift 2;;
        --assembler)    ASSEMBLER="$2"; shift 2;;
        --annotator)    ANNOTATOR="$2"; shift 2;;
        --taxonomy)     TAXONOMY="$2"; shift 2;;
        --cores)        CORES="$2"; shift 2;;
        --entry)        ENTRY="$2"; shift 2;;
        --dry-run)      DRYRUN="-n -p"; shift;;
        --busco)        BUSCO=true; shift;;
        --eggnog)       EGGNOG=true; shift;;
        --rgi)          RGI=true; shift;;
        --antismash)    ANTISMASH=true; shift;;
        --interproscan) INTERPROSCAN=true; shift;;
        --canu)         CANU=true; shift;;
        --read-taxonomy)READ_TAXONOMY=true; shift;;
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
with open('$PRISM_HOME/pipeline/config/run_config.json') as f:
    config = json.load(f)
config['global']['assembler'] = '$ASSEMBLER'
config['global']['run_read_taxonomy'] = True if '$READ_TAXONOMY' == 'true' else False
config['global']['annotator'] = '$ANNOTATOR'
config['global']['taxonomy_tool'] = '$TAXONOMY'
config['global']['entry_point'] = '$ENTRY'
config['global']['preprocess'] = '$PREPROCESS' if '$PREPROCESS' != '' else 'none'
config['global']['run_busco'] = True if '$BUSCO' == 'true' else False
config['global']['run_eggnog'] = True if '$EGGNOG' == 'true' else False
config['global']['run_rgi'] = True if '$RGI' == 'true' else False
config['global']['run_antismash'] = True if '$ANTISMASH' == 'true' else False
config['global']['run_interproscan'] = True if '$INTERPROSCAN' == 'true' else False
config['autocycler']['use_canu'] = True if '$CANU' == 'true' else False
with open('$PRISM_HOME/pipeline/config/run_config_runtime.json', 'w') as f:
    json.dump(config, f, indent=4)
"

# Run Snakemake
mkdir -p logs
snakemake \
    --use-singularity \
    --singularity-args "--bind /project --bind /scratch --bind $HOME --bind /project/def-cottenie/rjafri/medaka_models:/usr/local/lib/python3.12/site-packages/medaka/data" \
    -s $PRISM_HOME/pipeline/Snakefile \
    --configfile $PRISM_HOME/pipeline/config/run_config_runtime.json \
    --cores $CORES \
    --rerun-incomplete \
    --keep-going \
    $DRYRUN \
    2>&1 | tee logs/prism_$(date +%Y%m%d_%H%M%S).log

EXIT_CODE=${PIPESTATUS[0]}

if [ -z "$DRYRUN" ] && [ $EXIT_CODE -eq 0 ]; then
    print_completion
elif [ -z "$DRYRUN" ] && [ $EXIT_CODE -ne 0 ]; then
    echo ""
    echo -e "  ${RED}──────────────────────────────────────────────────────────────${NC}"
    echo -e "  ${RED}${BOLD}Something went wrong. Check the log above for details.${NC}"
    echo -e "  ${RED}Log saved to: logs/prism_*.log${NC}"
    echo -e "  ${RED}──────────────────────────────────────────────────────────────${NC}"
    echo ""
fi
