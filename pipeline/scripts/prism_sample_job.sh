#!/bin/bash
# Usage: prism_sample_job.sh SAMPLE DEMUX_DIR BARCODE [PREPROCESS]
set -eo pipefail
SAMPLE=$1
DEMUX=$2
BARCODE=$3
PRE=${4:-filtlong}
RUNS=$HOME/scratch/prism_runs
module load StdEnv/2023 apptainer/1.4.5 samtools/1.22.1
source ~/miniforge3/etc/profile.d/conda.sh
conda activate genomics-dashboard
export PRISM_HOME=$HOME/epic-genomics-pipeline
export APPTAINER_CACHEDIR=$HOME/scratch/apptainer_cache_main
export APPTAINER_TMPDIR=$HOME/scratch/apptainer_tmp
READS=$(ls "$DEMUX"/*_"$BARCODE".fastq.gz 2>/dev/null | head -1 || true)
if [ -z "$READS" ]; then
    echo "No demultiplexed reads for $BARCODE in $DEMUX"
    exit 1
fi
N=$(zcat "$READS" | awk 'END{print int(NR/4)}')
echo "$SAMPLE ($BARCODE): $N reads"
if [ "$N" -lt 1000 ]; then
    echo "Too few reads to assemble, stopping."
    exit 1
fi
IN="$RUNS/$SAMPLE/input/seqs.fastq.gz"
if [ -e "$IN" ] && [ ! -L "$IN" ]; then
    echo "$IN already exists as a real file; not overwriting."
    exit 1
fi
mkdir -p "$RUNS/$SAMPLE/input"
ln -sf "$READS" "$IN"
cd "$RUNS/$SAMPLE"
"$HOME/bin/prism" --cores 16 --rgi --interproscan --metacerberus \
    --microbeannotator --preprocess "$PRE"
