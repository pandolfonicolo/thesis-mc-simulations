#!/bin/bash
#===============================================================
# submit_glucose_v3_parallel.sh
#
# Submits PARALLEL run of the glucose v3 full-spectrum simulation:
#   1) LSF job array [1-1401]: each task runs 3 MC sims for one λ
#   2) Gather job: waits for all array tasks, then combines results
#
# V3: 400–1800 nm at 1 nm resolution, 13M photons, 15h wall time.
#
# Usage:   bash submit_glucose_v3_parallel.sh
#===============================================================

set -e

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
cd "$SCRIPT_DIR"

echo "=== Submitting PARALLEL glucose_v3 job array ==="
echo "    Full spectrum 400–1800 nm at 1 nm (1401 wavelengths)"
echo "    13M photons per wavelength, 15h wall time per worker"

# Number of wavelengths — must match config_glucose_v3.m lambdaVec
# 400:1:1800 = 1401
# LSF max job array index is 1000, so we split into two arrays:
#   Array A: indices 1–1000   (wavelengths 400–1399 nm)
#   Array B: indices 1001–1401 (wavelengths 1400–1800 nm)
NLAMBDA=1401
SPLIT=1000
echo "Number of wavelengths: $NLAMBDA (split into [1-$SPLIT] + [$((SPLIT+1))-$NLAMBDA])"

# ---------- Job array A: indices 1–1000 --------------------------
ARRAY_A=$(bsub -J "GlucoseV3A[1-${SPLIT}]" \
     -q hpc \
     -n 1 \
     -R "rusage[mem=4GB]" \
     -W 15:00 \
     -o "$SCRIPT_DIR/v3_worker_%J_%I.out" \
     -e "$SCRIPT_DIR/v3_worker_%J_%I.err" \
     << 'EOF'
#!/bin/bash
module load matlab/R2024b
cd "$LS_SUBCWD"
matlab -batch "analysis_glucose_v3_worker"
EOF
)
echo "$ARRAY_A"

# ---------- Job array B: indices 1001–1401 -----------------------
ARRAY_B=$(bsub -J "GlucoseV3B[$((SPLIT+1))-${NLAMBDA}]" \
     -q hpc \
     -n 1 \
     -R "rusage[mem=4GB]" \
     -W 15:00 \
     -o "$SCRIPT_DIR/v3_worker_%J_%I.out" \
     -e "$SCRIPT_DIR/v3_worker_%J_%I.err" \
     << 'EOF'
#!/bin/bash
module load matlab/R2024b
cd "$LS_SUBCWD"
matlab -batch "analysis_glucose_v3_worker"
EOF
)
echo "$ARRAY_B"

# ---------- Gather job: runs after BOTH arrays complete ----------
GATHER_JOB=$(bsub -J "GlucoseV3_gather" \
     -q hpc \
     -n 1 \
     -R "rusage[mem=4GB]" \
     -W 01:00 \
     -w "done(GlucoseV3A) && done(GlucoseV3B)" \
     -o "$SCRIPT_DIR/v3_gather_%J.out" \
     -e "$SCRIPT_DIR/v3_gather_%J.err" \
     << 'EOF'
#!/bin/bash
module load matlab/R2024b
cd "$LS_SUBCWD"
matlab -batch "analysis_glucose_v3_gather"
EOF
)

echo "$GATHER_JOB"
echo ""
echo "=== All jobs submitted (2 arrays + 1 gather) ==="
echo "Monitor with:  bjobs -w"
echo "Peek output :  bpeek <jobid>"
echo ""
echo "After completion, download results:"
echo "  scp dtu-hpc:~/MCmatlab/thesis-mc-simulations/hpc/v3/glucose_v3_results_Temple.mat hpc/v3/"
