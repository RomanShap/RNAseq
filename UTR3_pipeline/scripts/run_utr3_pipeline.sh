#!/usr/bin/env bash
# run_utr3_pipeline.sh
#
# Shell wrapper for the UTR3_pipeline. Executes the main R script with a
# configuration file. Default is the shared config at
# ../shared/config.yml relative to this script.

set -eo pipefail

# Determine directory of this script and pipeline root
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PIPELINE_ROOT="$(dirname "$SCRIPT_DIR")"

# If a configuration file is provided use it, otherwise fall back to
# shared/config.yml in the top-level RNAseq_publish/shared directory.
DEFAULT_CONFIG="$PIPELINE_ROOT/../shared/config.yml"
CONFIG_FILE="${1:-$DEFAULT_CONFIG}"

if [[ ! -f "$CONFIG_FILE" ]]; then
  echo "Configuration file not found: $CONFIG_FILE" >&2
  exit 1
fi

echo "Running UTR3_pipeline with config: $CONFIG_FILE"

if ! command -v tmux >/dev/null 2>&1; then
  echo "Error: 'tmux' command not found in PATH. Please install tmux to run in background." >&2
  exit 1
fi

TS="$(date +%Y%m%d_%H%M%S)"
TMUX_SESSION="UTR3_pipeline_${TS}"
LOG_DIR="$PIPELINE_ROOT/logs"
LOG_PATH="${LOG_DIR}/UTR3_pipeline_${TS}.log"
mkdir -p "${LOG_DIR}"

echo "[run_UTR3_pipeline] Starting tmux session '${TMUX_SESSION}'..."
echo "[run_UTR3_pipeline] Log: ${LOG_PATH}"

tmux new-session -d -s "${TMUX_SESSION}" bash -lc "
set -o pipefail
exec >\"${LOG_PATH}\" 2>&1
echo \"[run_UTR3_pipeline] Started at \$(date -Is)\"

if command -v conda >/dev/null 2>&1; then
  eval \"\$(conda shell.bash hook)\"
  conda activate \"\${RNASEQ_CONDA_ENV:-bioenv}\"
fi

cd \"${PIPELINE_ROOT}\"
Rscript scripts/UTR3_main.R \"${CONFIG_FILE}\"
status=\$?
msg=\"[run_UTR3_pipeline] Finished (exit=\${status}) - config: ${CONFIG_FILE} - log: ${LOG_PATH}\"
echo \"\${msg}\"

if command -v notify-send >/dev/null 2>&1; then
  notify-send \"UTR3 pipeline\" \"\${msg}\"
elif command -v wall >/dev/null 2>&1; then
  echo \"\${msg}\" | wall
fi

tmux kill-session -t \"${TMUX_SESSION}\"
exit \${status}
"

echo "[run_UTR3_pipeline] Running in background. Use: tmux attach -t ${TMUX_SESSION}"

