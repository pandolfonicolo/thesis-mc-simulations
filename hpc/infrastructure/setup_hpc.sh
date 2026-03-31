#!/bin/bash
# setup_hpc.sh — One-time setup: upload MCmatlab to DTU HPC
#
# Usage:
#   chmod +x setup_hpc.sh
#   ./setup_hpc.sh YOUR_DTU_USERNAME
#
# This script:
#   1) Creates ~/MCmatlab/ on the HPC
#   2) Uploads the entire MCmatlab project via rsync
#   3) Copies the HPC compute scripts into place

set -e

if [ -z "$1" ]; then
  echo "Usage: ./setup_hpc.sh YOUR_DTU_USERNAME"
  echo "Example: ./setup_hpc.sh s123456"
  exit 1
fi

USER="$1"
HPC_HOST="transfer.gbar.dtu.dk"
HPC_DIR="~/MCmatlab"

# Get the directory where this script lives
SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
PROJECT_DIR="$(cd "$SCRIPT_DIR/../.." && pwd)"

echo "===========================================" 
echo "DTU HPC Setup — MCmatlab upload"
echo "===========================================" 
echo "  Local project: $PROJECT_DIR"
echo "  HPC target:    ${USER}@${HPC_HOST}:${HPC_DIR}/"
echo ""

# Create remote directory
echo "[1/3] Creating remote directory..."
ssh "${USER}@${HPC_HOST}" "mkdir -p ${HPC_DIR}"

# Upload project (excluding .git, large binaries, etc.)
echo "[2/3] Uploading MCmatlab project via rsync..."
rsync -avz --progress \
  --exclude '.git' \
  --exclude '.DS_Store' \
  --exclude '*.mex*' \
  --exclude '*.o' \
  --exclude 'x264/' \
  "$PROJECT_DIR/" "${USER}@${HPC_HOST}:${HPC_DIR}/"

echo "[3/3] Setting permissions on job scripts..."
ssh "${USER}@${HPC_HOST}" "chmod +x ${HPC_DIR}/thesis-mc-simulations/hpc/v2/submit_glucose_v2.sh ${HPC_DIR}/thesis-mc-simulations/hpc/v2/submit_glucose_v2_parallel.sh ${HPC_DIR}/thesis-mc-simulations/hpc/v3/submit_glucose_v3_parallel.sh"

echo ""
echo "==========================================="
echo "Upload complete!"
echo "==========================================="
echo ""
echo "Next steps:"
echo "  1) SSH into HPC:   ssh ${USER}@login1.hpc.dtu.dk"
echo "  2) Get a shell:    linuxsh"
echo "  3) Go to project:  cd ~/MCmatlab/thesis-mc-simulations/hpc"
echo "  4) Check MATLAB:   module avail matlab"
echo "  5) Submit job:     bsub < submit_glucose_v2.sh"
echo "  6) Monitor:        bjobs"
echo ""
