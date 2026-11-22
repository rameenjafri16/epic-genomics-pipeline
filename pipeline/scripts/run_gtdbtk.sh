#!/bin/bash
#SBATCH --account=def-cottenie
#SBATCH --time=06:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=180G
#SBATCH --job-name=gtdbtk
#SBATCH --output=/scratch/rjafri/gtdbtk/run_%j.out
set -euo pipefail
module load StdEnv/2023 apptainer/1.4.5
export APPTAINERENV_GTDBTK_DATA_PATH=/scratch/rjafri/gtdbtk/db
SIF=/project/def-cottenie/rjafri/containers/gtdbtk_2.8.0.sif
RUNS=$(readlink -f $HOME/scratch/prism_runs)
WORK=/scratch/rjafri/gtdbtk/run_${SLURM_JOB_ID}
mkdir -p "$WORK/genomes"
USED=""
for S in "$@"; do
    P="$RUNS/$S/prism_outputs/03_polishing/medaka/polished.fasta"
    if [ -s "$P" ]; then
        ln -s "$(readlink -f "$P")" "$WORK/genomes/$S.fasta"
        USED="$USED $S"
    else
        echo "Skipping $S: no polished assembly"
    fi
done
if [ -z "$USED" ]; then echo "No assemblies to classify"; exit 1; fi
apptainer exec --bind /scratch --bind /project "$SIF" gtdbtk classify_wf \
    --genome_dir "$WORK/genomes" --out_dir "$WORK/out" --extension fasta --cpus 16
for S in $USED; do
    DEST="$RUNS/$S/prism_outputs/08_taxonomy/gtdbtk"
    mkdir -p "$DEST"
    for F in "$WORK"/out/classify/gtdbtk.bac120.summary.tsv "$WORK"/out/classify/gtdbtk.ar53.summary.tsv; do
        if [ -s "$F" ]; then
            { head -1 "$F"; grep -P "^$S\t" "$F" || true; } > "$DEST/$(basename "$F")"
        fi
    done
done
echo DONE
