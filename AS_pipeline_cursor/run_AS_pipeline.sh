#!/usr/bin/env bash

## Small helper script to run the AS pipeline in a tmux session using the bioenv conda env.
## Usage (from anywhere):
##   bash /hdd/home/roman/RNAseq/AS_pipeline_cursor/run_AS_pipeline.sh [optional_path_to_config.yml]
##
## If no config path is given, the pipeline will use the default:
##   /hdd/home/roman/FETseq/Alternative_splicing_pipeline_cursor_output2/config/config.yml

set -eo pipefail

# Default to the FETseq AS project config unless an explicit path is given
CONFIG_PATH="${1:-/hdd/home/roman/FETseq/Alternative_splicing_pipeline_cursor_output2/config/config.yml}"

if ! command -v tmux >/dev/null 2>&1; then
  echo "Error: 'tmux' command not found in PATH. Please install tmux to run in background." >&2
  exit 1
fi

TS="$(date +%Y%m%d_%H%M%S)"
TMUX_SESSION="AS_pipeline_${TS}"
LOG_DIR="/hdd/home/roman/RNAseq/AS_pipeline_cursor/logs"
LOG_PATH="${LOG_DIR}/AS_pipeline_${TS}.log"
mkdir -p "${LOG_DIR}"
touch "${LOG_PATH}"

echo "[run_AS_pipeline] Starting tmux session '${TMUX_SESSION}'..."
echo "[run_AS_pipeline] Log: ${LOG_PATH}"

tmux new-session -d -s "${TMUX_SESSION}" bash -lc "
set -o pipefail
exec >\"${LOG_PATH}\" 2>&1
echo \"[run_AS_pipeline] Started at \$(date -Is)\"

if command -v conda >/dev/null 2>&1; then
  # shellcheck source=/dev/null
  eval \"\$(conda shell.bash hook)\"
  conda activate bioenv
else
  echo \"Error: 'conda' command not found in PATH. Make sure conda is installed and available.\" >&2
  exit 1
fi

cd /hdd/home/roman/RNAseq/AS_pipeline_cursor
Rscript scripts/AS_main.R \"${CONFIG_PATH}\" >\"${LOG_PATH}\" 2>&1
status=\$?
msg=\"[run_AS_pipeline] Finished (exit=\${status}) - config: ${CONFIG_PATH} - log: ${LOG_PATH}\"
echo \"\${msg}\" >>\"${LOG_PATH}\"

if command -v notify-send >/dev/null 2>&1; then
  notify-send \"AS pipeline\" \"\${msg}\"
elif command -v wall >/dev/null 2>&1; then
  echo \"\${msg}\" | wall
fi

tmux kill-session -t \"${TMUX_SESSION}\"
exit \${status}
"

echo "[run_AS_pipeline] Running in background. Use: tmux attach -t ${TMUX_SESSION}"

