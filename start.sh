#!/bin/bash

# EPIC GENOME PIPELINE — start script
# Usage: ./start.sh [options]

# Default values
ASSEMBLER="flye"
ANNOTATOR="bakta"
TAXONOMY="fastani"
CORES=4
ENTRY="assembly"
DRYRUN=""

# Parse arguments
while [[ $# -gt 0 ]]; do
    case $1 in
        --assembler)
            ASSEMBLER="$2"
            shift 2;;
        --annotator)
            ANNOTATOR="$2"
            shift 2;;
        --taxonomy)
            TAXONOMY="$2"
            shift 2;;
        --cores)
            CORES="$2"
            shift 2;;
        --entry)
            ENTRY="$2"
            shift 2;;
        --dry-run)
            DRYRUN="-n -p"
            shift;;
        --help)
            echo ""
            echo "Usage: ./start.sh [options]"
            echo ""
            echo "Options:"
            echo "  --assembler   flye or autocycler (default: flye)"
            echo "  --annotator   bakta, metacerberus, or microbeannotator (default: bakta)"
            echo "  --taxonomy    fastani, gtdbtk, or both (default: fastani)"
            echo "  --cores       number of CPU cores (default: 4)"
            echo "  --entry       entry point step: assembly, polishing, annotation, taxonomy (default: assembly)"
            echo "  --dry-run     show what would run without executing"
            echo "  --help        show this message"
            echo ""
            echo "Examples:"
            echo "  ./start.sh"
            echo "  ./start.sh --assembler autocycler --cores 8"
            echo "  ./start.sh --annotator microbeannotator --taxonomy both"
            echo "  ./start.sh --dry-run"
            echo ""
            exit 0;;
        *)
            echo "Unknown argument: $1"
            echo "Run ./start.sh --help for usage"
            exit 1;;
    esac
done

echo "  now running rameens epic genome pipeline!!"
echo "  Assembler:  $ASSEMBLER"
echo "  Annotator:  $ANNOTATOR"
echo "  Taxonomy:   $TAXONOMY"
echo "  Cores:      $CORES"
echo "  Entry:      $ENTRY"
if [ -n "$DRYRUN" ]; then
    echo "  Mode:       DRY RUN"
fi

# Write runtime config overrides
python3 -c "
import json
with open('pipeline/config/run_config.json') as f:
    config = json.load(f)
config['global']['assembler'] = '$ASSEMBLER'
config['global']['annotator'] = '$ANNOTATOR'
config['global']['taxonomy_tool'] = '$TAXONOMY'
config['global']['entry_point'] = '$ENTRY'
with open('pipeline/config/run_config_runtime.json', 'w') as f:
    json.dump(config, f, indent=4)
"

# Run Snakemake with runtime config
snakemake \
    --use-conda \
    --conda-frontend conda \
    -s pipeline/Snakefile \
    --configfile pipeline/config/run_config_runtime.json \
    --cores $CORES \
    $DRYRUN
