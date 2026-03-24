#!/bin/bash
# run_steps_10_99.sh
# Script to run only steps 10 and 99 of the AS pipeline

set -eo pipefail

# Determine directory of this script and pipeline root
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PIPELINE_ROOT="$(dirname "$SCRIPT_DIR")"

# Get config path (default to shared/config.yml in top-level project)
DEFAULT_CONFIG="$PIPELINE_ROOT/../shared/config.yml"
CONFIG_FILE="${1:-$DEFAULT_CONFIG}"

if [[ ! -f "$CONFIG_FILE" ]]; then
    echo "Configuration file not found: $CONFIG_FILE" >&2
    exit 1
fi

if ! command -v tmux >/dev/null 2>&1; then
    echo "Error: 'tmux' command not found in PATH. Please install tmux to run in background." >&2
    exit 1
fi

TS="$(date +%Y%m%d_%H%M%S)"
TMUX_SESSION="AS_steps_10_99_${TS}"
LOG_DIR="$PIPELINE_ROOT/logs"
LOG_PATH="${LOG_DIR}/AS_steps_10_99_${TS}.log"
mkdir -p "${LOG_DIR}"

echo "[run_AS_steps_10_99] Starting tmux session '${TMUX_SESSION}'..."
echo "[run_AS_steps_10_99] Log: ${LOG_PATH}"

tmux new-session -d -s "${TMUX_SESSION}" bash -lc "
set -o pipefail
exec >\"${LOG_PATH}\" 2>&1
echo \"[run_AS_steps_10_99] Started at \$(date -Is)\"

if command -v conda >/dev/null 2>&1; then
  eval \"\$(conda shell.bash hook)\"
  conda activate \"\${RNASEQ_CONDA_ENV:-bioenv}\"
fi

cd \"${PIPELINE_ROOT}\"
Rscript scripts/run_steps_10_99.R \"${CONFIG_FILE}\"
status=\$?
msg=\"[run_AS_steps_10_99] Finished (exit=\${status}) - config: ${CONFIG_FILE} - log: ${LOG_PATH}\"
echo \"\${msg}\"

if command -v notify-send >/dev/null 2>&1; then
  notify-send \"AS steps 10-99\" \"\${msg}\"
elif command -v wall >/dev/null 2>&1; then
  echo \"\${msg}\" | wall
fi

tmux kill-session -t \"${TMUX_SESSION}\"
exit \${status}
"

echo "[run_AS_steps_10_99] Running in background. Use: tmux attach -t ${TMUX_SESSION}"


