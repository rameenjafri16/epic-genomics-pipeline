#!/bin/bash

# Run pipeline
snakemake --use-conda --conda-frontend conda -s pipeline/Snakefile --cores "${1:-4}"
