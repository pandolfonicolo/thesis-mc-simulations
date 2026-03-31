#!/bin/sh
### LSF job script for DTU HPC — glucose_v2 Monte Carlo
### Submit with: bsub < submit_glucose_v2.sh

# -- Job name --
#BSUB -J GlucoseV2_MC

# -- Queue (use 'hpc' for general CPU, or 'gpuv100' if CUDA-MC is used) --
#BSUB -q hpc

# -- Memory per core --
#BSUB -R "rusage[mem=4GB]"

# -- Email notifications (begin + end) --
#BSUB -B
#BSUB -N
## Uncomment and set your email:
##BSUB -u your_dtu_email@dtu.dk

# -- Output and error files --
#BSUB -o glucose_v2_Output_%J.txt
#BSUB -e glucose_v2_Error_%J.txt

# -- Wall clock time: 10 hours (adjust based on nPhotons & nLambda) --
#BSUB -W 10:00

# -- Number of cores (1 for serial MC; increase if using parfor) --
#BSUB -n 1

# -- End of LSF options --

# ======== SETUP ========
# Load MATLAB module (check available versions with: module avail matlab)
module load matlab/R2024b  # adjust to latest available version

# Navigate to the MCmatlab root (the compute script does cd internally,
# but we set it here so MATLAB can find the +MCmatlab package)
cd ~/MCmatlab/thesis-mc-simulations/hpc/v2

# ======== RUN ========
echo "Starting glucose_v2 MC simulation at $(date)"
echo "Hostname: $(hostname)"
echo "MATLAB: $(which matlab)"

matlab -batch "analysis_glucose_v2_compute" > glucose_v2_log_${LSB_JOBID}.txt 2>&1

echo "Finished at $(date)"
echo "Results saved to glucose_v2_results_*.mat in hpc/v2/"
