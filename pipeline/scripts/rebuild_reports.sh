#!/bin/bash
#SBATCH --account=def-cottenie
#SBATCH --time=00:30:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --job-name=prism_reports
#SBATCH --output=/home/rjafri/scratch/prism_runs/slurm_%x_%j.out
source ~/miniforge3/etc/profile.d/conda.sh
conda activate genomics-dashboard
SCRIPT=$HOME/epic-genomics-pipeline/pipeline/scripts/generate_isolate_report.py
for S in "$@"; do
    D=$HOME/scratch/prism_runs/$S
    if [ ! -d "$D/prism_outputs" ]; then
        echo "Skipping $S: no prism_outputs"
        continue
    fi
    cd "$D" && mkdir -p html && python3 "$SCRIPT" --output html/report.html || echo "Report failed for $S"
done
echo DONE
