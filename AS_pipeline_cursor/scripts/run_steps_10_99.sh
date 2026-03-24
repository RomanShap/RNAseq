#!/bin/bash
# run_steps_10_99.sh
# Script to run only steps 10 and 99 of the AS pipeline

set -euo pipefail

# Get config path (default to config/config.yml in project root)
CONFIG_FILE="${1:-config/config.yml}"

# Determine project root from config file location
if [[ "$CONFIG_FILE" == /* ]]; then
    # Absolute path
    PROJECT_ROOT="$(dirname "$(dirname "$CONFIG_FILE")")"
else
    # Relative path - assume we're in project root
    PROJECT_ROOT="$(pwd)"
fi

cd "$PROJECT_ROOT"

# Activate conda environment if conda is available
if command -v conda &> /dev/null; then
    # Try to activate base environment (or the one that has R packages)
    eval "$(conda shell.bash hook)"
    conda activate base 2>/dev/null || true
fi

# Run the R script
Rscript /hdd/home/roman/RNAseq/AS_pipeline_cursor/scripts/run_steps_10_99.R "$CONFIG_FILE" 2>&1 | tee logs/run_steps_10_99_$(date +%Y%m%d_%H%M%S).log


