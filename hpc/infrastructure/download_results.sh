#!/bin/bash
# download_results.sh — Download HPC results to local machine
#
# Usage:
#   chmod +x download_results.sh
#   ./download_results.sh YOUR_DTU_USERNAME

set -e

if [ -z "$1" ]; then
  echo "Usage: ./download_results.sh YOUR_DTU_USERNAME"
  echo "Example: ./download_results.sh s123456"
  exit 1
fi

USER="$1"
HPC_HOST="transfer.gbar.dtu.dk"
HPC_DIR="~/MCmatlab/thesis-mc-simulations/hpc"

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
HPC_PARENT="$(cd "$SCRIPT_DIR/.." && pwd)"

echo "Downloading results from HPC..."

# Download v2 results
scp "${USER}@${HPC_HOST}:${HPC_DIR}/v2/glucose_v2_results_*.mat" "$HPC_PARENT/v2/" 2>/dev/null && \
  echo "  v2 .mat files downloaded." || \
  echo "  No v2 .mat files found yet — job may still be running."

# Download v3 results
scp "${USER}@${HPC_HOST}:${HPC_DIR}/v3/glucose_v3_results_*.mat" "$HPC_PARENT/v3/" 2>/dev/null && \
  echo "  v3 .mat files downloaded." || \
  echo "  No v3 .mat files found yet — job may still be running."

# Download log files (v2)
scp "${USER}@${HPC_HOST}:${HPC_DIR}/v2/glucose_v2_log_*.txt" "$HPC_PARENT/v2/" 2>/dev/null && \
  echo "  v2 log files downloaded." || \
  echo "  No v2 log files found."

# Download LSF output/error files (v2)
scp "${USER}@${HPC_HOST}:${HPC_DIR}/v2/glucose_v2_Output_*.txt" "$HPC_PARENT/v2/" 2>/dev/null && \
  echo "  v2 LSF output files downloaded." || \
  echo "  No v2 LSF output files found."

scp "${USER}@${HPC_HOST}:${HPC_DIR}/v2/glucose_v2_Error_*.txt" "$HPC_PARENT/v2/" 2>/dev/null && \
  echo "  v2 LSF error files downloaded." || \
  echo "  No v2 LSF error files found.""

echo ""
echo "Done. Run plotting scripts locally:"
echo "  v2: analysis_glucose_v2_plot.m  (in hpc/v2/)"
echo "  v3: analysis_glucose_v3_plot.m  (in hpc/v3/)"
