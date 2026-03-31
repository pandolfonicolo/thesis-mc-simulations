#!/bin/bash
#===============================================================
# submit_glucose_v2_parallel.sh
#
# Submits a PARALLEL run of the glucose v2 simulation:
#   1) LSF job array [1-102]: each task runs 3 MC sims for one λ
#   2) Gather job: waits for all array tasks, then combines results
#
# Usage:   bash submit_glucose_v2_parallel.sh
#===============================================================

set -e

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
cd "$SCRIPT_DIR"

echo "=== Submitting PARALLEL glucose_v2 job array ==="

# Number of wavelengths — must match config_glucose_v2.m lambdaVec
# 700:10:1200 (51) + 1400:10:1900 (51) = 102
NLAMBDA=102
echo "Number of wavelengths: $NLAMBDA"

# ---------- Job array: $NLAMBDA wavelengths ----------------------
# Each task gets 8 GB, 1 core, up to 12 hours wall-time.
# With the array, LSF schedules tasks on available slots.
ARRAY_JOB=$(bsub -J "GlucoseV2[1-${NLAMBDA}]" \
     -q hpc \
     -n 1 \
     -R "rusage[mem=8GB]" \
     -W 12:00 \
     -o "$SCRIPT_DIR/worker_%J_%I.out" \
     -e "$SCRIPT_DIR/worker_%J_%I.err" \
     << 'EOF'
#!/bin/bash
module load matlab/R2024b
cd "$LS_SUBCWD"
matlab -batch "analysis_glucose_v2_worker"
EOF
)

# Extract the job ID number from bsub output (e.g. "Job <12345> is submitted ...")
ARRAY_JOBID=$(echo "$ARRAY_JOB" | grep -oP '(?<=<)\d+(?=>)')
echo "$ARRAY_JOB"
echo "Array job ID: $ARRAY_JOBID"

# ---------- Gather job: runs after all array tasks complete ------
GATHER_JOB=$(bsub -J "GlucoseV2_gather" \
     -q hpc \
     -n 1 \
     -R "rusage[mem=2GB]" \
     -W 00:30 \
     -w "done(GlucoseV2)" \
     -o "$SCRIPT_DIR/gather_%J.out" \
     -e "$SCRIPT_DIR/gather_%J.err" \
     << 'EOF'
#!/bin/bash
module load matlab/R2024b
cd "$LS_SUBCWD"
matlab -batch "analysis_glucose_v2_gather"
EOF
)

echo "$GATHER_JOB"
echo ""
echo "=== All jobs submitted ==="
echo "Monitor with:  bjobs -w"
echo "Peek output :  bpeek <jobid>"
echo ""
echo "After completion, download results:"
echo "  scp dtu-hpc:~/MCmatlab/thesis-mc-simulations/hpc/v2/glucose_v2_results_Temple.mat hpc/v2/"
