#!/bin/bash
# Usage: prism_submit_run.sh RUN_DIR SAMPLE_SHEET [KIT] [BOTH_ENDS] [PREPROCESS] [AFTER_JOB]
# SAMPLE_SHEET: CSV lines of barcode,sample (e.g. barcode01,AJ4)
set -euo pipefail
RUN=$(readlink -f "$1")
SHEET=$(readlink -f "$2")
KIT=${3:-EXP-NBD104}
BOTH=${4:-no}
PRE=${5:-filtlong}
AFTER=${6:-}
SCRIPTS=$HOME/epic-genomics-pipeline/pipeline/scripts
RUN_NAME=$(basename "$(dirname "$RUN")")
OUT=$HOME/scratch/rebasecall/$RUN_NAME
RUNS=$HOME/scratch/prism_runs
mkdir -p "$HOME/scratch/rebasecall" "$OUT"
DEP=""
if [ -n "$AFTER" ]; then DEP="--dependency=afterok:$AFTER"; fi
BC_JOB=$(sbatch --parsable $DEP "$SCRIPTS/rebasecall_demux.sh" "$RUN" "$OUT" "$KIT" "$BOTH")
echo "Basecall and demux job: $BC_JOB"
SAMPLES=""
JIDS=""
while IFS=, read -r BARCODE SAMPLE || [ -n "$BARCODE" ]; do
    BARCODE=$(echo "$BARCODE" | tr -d '[:space:]')
    SAMPLE=$(echo "$SAMPLE" | tr -d '[:space:]')
    if [ -z "$BARCODE" ] || [ "$BARCODE" = "barcode" ]; then continue; fi
    case "$BARCODE" in
        \#*) continue;;
        barcode*) ;;
        *) BARCODE=barcode$(printf '%02d' "$((10#$BARCODE))");;
    esac
    JID=$(sbatch --parsable --dependency=afterok:$BC_JOB --account=def-cottenie \
        --cpus-per-task=16 --mem=128G --time=24:00:00 --job-name="prism_$SAMPLE" \
        --output="$RUNS/slurm_%x_%j.out" \
        "$SCRIPTS/prism_sample_job.sh" "$SAMPLE" "$OUT/demux" "$BARCODE" "$PRE")
    echo "$SAMPLE ($BARCODE): job $JID"
    SAMPLES="$SAMPLES $SAMPLE"
    JIDS="$JIDS:$JID"
done < "$SHEET"
if [ -z "$SAMPLES" ]; then echo "No samples in sheet"; exit 1; fi
GT_JOB=$(sbatch --parsable --dependency=afterany$JIDS "$SCRIPTS/run_gtdbtk.sh" $SAMPLES)
echo "GTDB-Tk job: $GT_JOB (starts when all sample jobs end)"
RP_JOB=$(sbatch --parsable --dependency=afterany:$GT_JOB "$SCRIPTS/rebuild_reports.sh" $SAMPLES)
echo "Report rebuild job: $RP_JOB (starts after GTDB-Tk)"
