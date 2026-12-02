#!/bin/bash
#SBATCH --account=def-cottenie
#SBATCH --gres=gpu:nvidia_h100_80gb_hbm3_1g.10gb:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=36:00:00
#SBATCH --job-name=rebasecall
#SBATCH --output=/home/rjafri/scratch/rebasecall/slurm_%x_%j.out
# Usage: sbatch rebasecall_demux.sh RUN_DIR OUT_DIR [KIT] [BOTH_ENDS yes|no]
set -euo pipefail
RUN=$1
OUT=$2
KIT=${3:-EXP-NBD104}
BOTH=${4:-no}
P=/project/def-cottenie/rjafri
DORADO=$P/dorado-0.9.6-linux-x64/bin/dorado
MODEL=$P/dorado_models/dna_r9.4.1_e8_sup@v3.6
POD5BIN=$P/envs/pod5c/bin
mkdir -p "$OUT"
POD5IN="$RUN/pod5"
REC=""
if [ ! -d "$POD5IN" ] && { [ -d "$RUN/pod5_pass" ] || [ -d "$RUN/pod5_fail" ]; }; then
    POD5IN="$RUN"
    REC="--recursive"
    echo "Using POD5 files from pod5_pass and pod5_fail under $RUN"
elif [ ! -d "$POD5IN" ]; then
    POD5IN="$OUT/pod5"
    mkdir -p "$POD5IN"
    echo "Converting FAST5 to POD5: $(date)"
    "$POD5BIN/pod5" convert fast5 "$RUN/fast5_pass" "$RUN/fast5_fail" \
        --recursive --threads 8 --output "$POD5IN/all.pod5"
fi
echo "Basecalling: $(date)"
"$DORADO" basecaller "$MODEL" "$POD5IN" $REC --device cuda:0 > "$OUT/basecalled.bam"
echo "Demultiplexing ($KIT, both ends: $BOTH): $(date)"
FLAGS=""
if [ "$BOTH" = "yes" ]; then FLAGS="--barcode-both-ends"; fi
"$DORADO" demux --kit-name "$KIT" $FLAGS --emit-fastq --threads 8 \
    --output-dir "$OUT/demux" "$OUT/basecalled.bam"
gzip -f "$OUT"/demux/*.fastq
for f in "$OUT"/demux/*.fastq.gz; do
    zcat "$f" | awk -v n="$(basename "$f")" 'END{printf "%s %d reads\n", n, NR/4}'
done
echo "DONE: $(date)"
