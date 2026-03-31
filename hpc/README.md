# HPC Pipeline - DTU Glucose Monte Carlo Simulations

Production-grade glucose sensing simulations on DTU HPC (LSF job scheduler).

Each wavelength runs as an **independent job-array task** (embarrassingly parallel), eliminating the need for MATLAB Parallel Computing Toolbox. Results are gathered into a single `.mat` file for local plotting.

## Architecture

```
config_glucose_vX.m              Single source of truth
        │
        ▼
submit_glucose_vX_parallel.sh    LSF job array [1-N]
        │
        ├── Worker 1: 3 MC sims for λ₁ → wl0001.mat
        ├── Worker 2: 3 MC sims for λ₂ → wl0002.mat
        ├── ...
        └── Worker N: 3 MC sims for λₙ → wlN.mat
                │
                ▼
analysis_glucose_vX_gather.m     Combines → glucose_vX_results_Temple.mat
                │
                ▼  (scp to local)
analysis_glucose_vX_plot.m       Figures on your Mac
```

## Versions

| | **v2** (`v2/`) | **v3** (`v3/`) |
|---|---|---|
| Wavelengths | 700-1200 + 1400-1900 nm (102 λ, 10 nm) | 400-1800 nm (1401 λ, 1 nm) |
| Photons/λ | 3 × 10⁶ | 13 × 10⁶ |
| MC runs/λ | 3 (baseline, +10% µ_a, -5% µ_s') | 3 (same) |
| Total CPU | 229 hours | 1581 hours |
| Wall clock | ~2 hours | ~15 hours |
| Body site | Temple | Temple |
| Status | Complete | **Complete (main results)** |

## Subfolders

### [`v2/`](v2/)

Dual-band exploration sweep: 102 wavelengths at 10 nm resolution, 3M photons. Fast turnaround for iterating on the method.

### [`v3/`](v3/)

Full-spectrum production sweep: 1401 wavelengths at 1 nm resolution, 13M photons. Main thesis results (Chapters 6-7).

### [`infrastructure/`](infrastructure/)

Shell scripts for one-time setup, deployment, and result download:

| Script | Purpose |
|--------|---------|
| `setup_hpc.sh` | Upload MCmatlab project to DTU HPC via rsync |
| `compile_mex.sh` | LSF job to compile MCmatlab MEX on HPC |
| `download_results.sh` | Download .mat results and logs to local machine |

## Quick Start

```bash
# 1. One-time: upload project
cd infrastructure && chmod +x *.sh
./setup_hpc.sh YOUR_DTU_ID

# 2. Submit v3 (main results)
ssh YOUR_DTU_ID@login1.hpc.dtu.dk
linuxsh
cd ~/MCmatlab/nicolo_thesis/hpc/v3
bash submit_glucose_v3_parallel.sh
bjobs -w

# 3. Download when done
./download_results.sh YOUR_DTU_ID

# 4. Plot locally
# Open MATLAB → run hpc/v3/analysis_glucose_v3_plot.m
```

## Detailed Documentation

See [`../docs/HPC_DOCUMENTATION.md`](../docs/HPC_DOCUMENTATION.md) for:
- SSH key setup for off-campus access
- Cluster hardware specs and queue limits
- Per-worker timing benchmarks
- Troubleshooting guide
- Performance optimisation roadmap
