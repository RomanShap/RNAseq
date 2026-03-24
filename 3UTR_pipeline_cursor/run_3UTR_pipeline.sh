#!/usr/bin/env bash

## Small helper script to run the 3'UTR pipeline in a tmux session using the bienv conda env.
## Usage (from anywhere):
##   bash /hdd/home/roman/RNAseq/3UTR_pipeline_cursor/run_3UTR_pipeline.sh [optional_path_to_config.yml]
##
## If no config path is given, the pipeline will use the default:
##   /hdd/home/roman/FETseq/3UTR_pipeline_cursor_output2/config/config.yml

set -eo pipefail

# Default to the FETseq 3UTR project config unless an explicit path is given
CONFIG_PATH="${1:-/hdd/home/roman/FETseq/3UTR_pipeline_cursor_output2/config/config.yml}"

if ! command -v tmux >/dev/null 2>&1; then
  echo "Error: 'tmux' command not found in PATH. Please install tmux to run in background." >&2
  exit 1
fi

TS="$(date +%Y%m%d_%H%M%S)"
TMUX_SESSION="UTR3_pipeline_${TS}"
LOG_DIR="/hdd/home/roman/RNAseq/3UTR_pipeline_cursor/logs"
LOG_PATH="${LOG_DIR}/3UTR_pipeline_${TS}.log"
mkdir -p "${LOG_DIR}"
touch "${LOG_PATH}"
ENV_NAME="bioenv"

echo "[run_3UTR_pipeline] Starting tmux session '${TMUX_SESSION}'..."
echo "[run_3UTR_pipeline] Log: ${LOG_PATH}"

tmux new-session -d -s "${TMUX_SESSION}" bash -lc "
set -o pipefail
exec >\"${LOG_PATH}\" 2>&1
echo \"[run_3UTR_pipeline] Started at \$(date -Is)\"

DEBUG_LOG_PATH=\"/hdd/home/roman/.cursor/debug.log\"
DEBUG_SESSION_ID=\"debug-session\"
log_ndjson() {
  local location=\"\$1\"
  local message=\"\$2\"
  local hypothesis_id=\"\$3\"
  local data=\"\$4\"
  # #region agent log
  if ! printf '{\"sessionId\":\"%s\",\"runId\":\"%s\",\"hypothesisId\":\"%s\",\"location\":\"%s\",\"message\":\"%s\",\"data\":%s,\"timestamp\":%s}\\n' \
    \"\${DEBUG_SESSION_ID}\" \
    \"pre-fix\" \
    \"\${hypothesis_id}\" \
    \"\${location}\" \
    \"\${message}\" \
    \"\${data:-{}}\" \
    \"\$(date +%s%3N)\" >> \"\${DEBUG_LOG_PATH}\" 2>/dev/null; then
    echo \"[run_3UTR_pipeline] Warning: cannot write to \${DEBUG_LOG_PATH}\" >> \"${LOG_PATH}\"
  fi
  # #endregion
}

if command -v conda >/dev/null 2>&1; then
  # shellcheck source=/dev/null
  eval \"\$(conda shell.bash hook)\"
else
  echo \"Error: 'conda' command not found in PATH. Make sure conda is installed and available.\" >&2
  exit 1
fi

# Ensure debug log directory exists for instrumentation
mkdir -p \"\$(dirname \"\${DEBUG_LOG_PATH}\")\" 2>/dev/null || true
touch \"\${DEBUG_LOG_PATH}\" 2>/dev/null || true

log_ndjson \"run_3UTR_pipeline.sh:conda\" \"Conda detected\" \"H1\" \"{\\\"conda_exe\\\":\\\"\${CONDA_EXE:-}\\\",\\\"conda_version\\\":\\\"\$(conda --version 2>/dev/null)\\\"}\"
log_ndjson \"run_3UTR_pipeline.sh:env\" \"Conda env list\" \"H1\" \"{\\\"envs\\\":\\\"\$(conda env list 2>/dev/null | tr '\\n' ';' | sed 's/\\\"/\\\\\\\"/g')\\\"}\"

cd /hdd/home/roman/RNAseq/3UTR_pipeline_cursor
log_ndjson \"run_3UTR_pipeline.sh:run\" \"Starting conda run\" \"H2\" \"{\\\"env\\\":\\\"${ENV_NAME}\\\",\\\"config\\\":\\\"${CONFIG_PATH}\\\"}\"
conda run -n \"${ENV_NAME}\" Rscript scripts/UTR3_main.R \"${CONFIG_PATH}\" >\"${LOG_PATH}\" 2>&1
status=\$?
log_ndjson \"run_3UTR_pipeline.sh:run\" \"Conda run finished\" \"H2\" \"{\\\"exit\\\":\${status}}\"
msg=\"[run_3UTR_pipeline] Finished (exit=\${status}) - config: ${CONFIG_PATH} - log: ${LOG_PATH}\"
echo \"\${msg}\" >>\"${LOG_PATH}\"

if command -v notify-send >/dev/null 2>&1; then
  notify-send \"3UTR pipeline\" \"\${msg}\"
elif command -v wall >/dev/null 2>&1; then
  echo \"\${msg}\" | wall
fi

tmux kill-session -t \"${TMUX_SESSION}\"
exit \${status}
"

echo "[run_3UTR_pipeline] Running in background. Use: tmux attach -t ${TMUX_SESSION}"
