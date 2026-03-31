# Monte Carlo Simulations for Non-Invasive Glucose Sensing

Monte Carlo light-transport simulations of LED-skin interaction for non-invasive glucose sensing, accompanying the M.Sc. thesis:

> **Feasibility of Non-Invasive Glucose Monitoring Using a Miniaturised Optical Sensor**
> Nicolò Pandolfo, DTU Health Technology, 2026

All simulations use [MCmatlab](https://github.com/ankrh/MCmatlab) (Anders K. Hansen, DTU) as the Monte Carlo engine.

---

## Overview

This repository contains the complete simulation codebase used in Chapters 6-7 of the thesis. It models photon transport through a two-layer skin model (epidermis + dermis) to evaluate the feasibility of detecting blood glucose changes via diffuse reflectance spectroscopy.

**What this repo covers:**
- Forward Monte Carlo simulations of LED illumination on skin
- Reflectance sensor geometry optimisation (emitter-detector gap sweep)
- Glucose sensing feasibility via perturbation-based differential reflectance
- Production HPC pipeline (DTU LSF cluster) for large-scale spectral sweeps

**What this repo does NOT contain:**
- Post-processing analysis of thesis claims (temperature confounding, body-site comparison, etc.)
- Thesis figure generation scripts
- The MCmatlab engine itself (see [Prerequisites](#prerequisites))

---

## Repository Structure

```
thesis-mc-simulations/
├── setup_paths.m          Centralised MATLAB path setup
├── simulations/
│   ├── forward/           Forward fluence-rate maps (4 LED configs)
│   ├── interaction/       LED-tissue interaction studies
│   ├── reflectance/       Reflected power vs. emitter-detector gap
│   └── glucose/           Local glucose sensing prototypes
├── hpc/
│   ├── v2/                Dual-band sweep (102 λ, 3M photons)
│   ├── v3/                Full-spectrum sweep (1401 λ, 13M photons)
│   └── infrastructure/    HPC setup, deploy, download scripts
├── utils/
│   └── props.m            Tissue optical property reference
├── docs/
│   ├── HPC_DOCUMENTATION.md
│   └── OPTICAL_MODEL_COMPARISON.md
├── data/                  Placeholder for .mat results (not tracked)
├── .gitignore
├── LICENSE
└── README.md
```

---

## Prerequisites

### MCmatlab

This code depends on [MCmatlab](https://github.com/ankrh/MCmatlab), a GPU-accelerated Monte Carlo simulator for photon transport in 3D voxelised media.

**Setup (Option A — recommended):** Place this repo inside the MCmatlab directory:
```
ankrh-MCmatlab-4/
├── +MCmatlab/
├── helperfuncs/
└── thesis-mc-simulations/   ← this repo
```

**Setup (Option B):** Set the `MCMATLAB_ROOT` environment variable:
```matlab
setenv('MCMATLAB_ROOT', '/path/to/ankrh-MCmatlab-4');
```

All scripts call `setup_paths()` which auto-detects MCmatlab via either method.

Compile MEX files before first use: open MATLAB, navigate to the MCmatlab root, and run `compile_mex_script`.

### MATLAB

- MATLAB R2023b or later (tested on R2024b)
- No additional toolboxes required for core simulations
- Signal Processing Toolbox needed only for Savitzky-Golay smoothing in plot scripts

---

## Tissue Model

All simulations share a common two-layer skin geometry derived from OCT measurements:

| Layer | Thickness | Optical properties |
|-------|-----------|-------------------|
| **Air** | 20 µm | Transparent |
| **Epidermis** | 117-230 µm (site-dependent) | Shimojo 2020 or constant |
| **Dermis** | Semi-infinite | Hemoglobin (VAD, SpO₂) + water + lipid |

Epidermal thickness is configurable per body site from OCT data:

| Body Site | Epidermis [µm] | VAD [%] |
|-----------|---------------|---------|
| Temple | 117.2 | 32.8 |
| Earlobe | 154.3 | 40.1 |
| Ankle | 153.6 | 17.4 |
| Fingertip | 229.6 | 36.4 |
| External wrist | 168.9 | 22.6 |
| Internal wrist | 146.8 | 20.5 |

---

## Simulations

### 1. Forward Simulations (`simulations/forward/`)

Visualise how LED light distributes inside tissue. Four LED configurations:

| Script | LED | Wavelength range | Tissue optics |
|--------|-----|-----------------|---------------|
| `sim_epigap_ocl450.m` | EPIGAP OCL-450 (broadband) | 420-1100 nm | Constant |
| `sim_epigap_ocl450_lambda.m` | EPIGAP OCL-450 | 420-1100 nm | Shimojo 2020 (λ-dependent) |
| `sim_osram_sfh4184.m` | OSRAM SFH 4184 (NIR) | 850-1050 nm | Constant |
| `sim_osram_sfh7014h.m` | OSRAM SFH 7014H (4-die RGBIR) | 400-1000 nm | Constant |

### 2. Interaction Studies (`simulations/interaction/`)

Same LED configurations as forward simulations, focused on LED-tissue coupling characterisation. Includes a variant with wavelength-dependent optics (Shimojo 2020).

### 3. Reflectance Sensor (`simulations/reflectance/`)

Emitter + 1x1 mm photodetector: measures reflected power vs. lateral gap distance.

| Script | LED | Purpose |
|--------|-----|---------|
| `sim_reflectance_epigap_ocl450.m` | EPIGAP OCL-450 | LED-specific reflectance |
| `sim_reflectance_gw_vjlpe1.m` | ams-OSRAM GW VJLPE1.CM | LED-specific reflectance |
| `sim_reflectance_kw_cwlpm3.m` | ams-OSRAM KW CWLPM3.TK | LED-specific reflectance |
| `analysis_reflectance.m` | Flat broadband (1 W) | Generic gap sweep |
| `run_gap_sweep.m` | — | Batch runner |

### 4. Glucose Sensing Prototypes (`simulations/glucose/`)

Perturbation-based approach: instead of running expensive MC at two glucose concentrations, extract sensitivity coefficients from small perturbations in µ_a and µ_s'.

| Script | Channels | Method |
|--------|----------|--------|
| `analysis_glucose_absorption.m` | Absorption only (2 MC runs/λ) | Mean optical path ⟨L_dermis⟩ |
| `analysis_glucose_full.m` | Absorption + scattering (3 MC runs/λ) | Adds optical clearing effect |

These local prototypes were superseded by the HPC production pipeline below.

---

## HPC Pipeline

Production simulations on DTU HPC (LSF job scheduler). Each wavelength runs as an independent job-array task.

### Architecture

```
config_glucose_vX.m          Single source of truth (wavelengths, tissue, photons)
        │
        ▼
submit_glucose_vX_parallel.sh   LSF job array [1-N]
        │
        ├── Worker 1 (λ₁): 3 MC runs → wl001.mat
        ├── Worker 2 (λ₂): 3 MC runs → wl002.mat
        ├── ...
        └── Worker N (λₙ): 3 MC runs → wlN.mat
                │
                ▼
analysis_glucose_vX_gather.m    Combines per-λ files → results.mat
                │
                ▼ (download to local)
analysis_glucose_vX_plot.m      Figures (local MATLAB)
```

### Versions

| | v2 (`hpc/v2/`) | v3 (`hpc/v3/`) |
|---|---|---|
| **Wavelengths** | 700-1200 + 1400-1900 nm (102 λ, 10 nm) | 400-1800 nm (1401 λ, 1 nm) |
| **Photons/λ** | 3 × 10⁶ | 13 × 10⁶ |
| **Total CPU** | 229 hours | 1581 hours |
| **Wall clock** | ~2 hours | ~15 hours |
| **Status** | Complete | **Complete (main results)** |

### Quick Start (HPC)

```bash
# 1. Upload project to DTU HPC
cd hpc/infrastructure
chmod +x setup_hpc.sh
./setup_hpc.sh YOUR_DTU_ID

# 2. Submit job array
ssh YOUR_DTU_ID@login1.hpc.dtu.dk
cd ~/MCmatlab/thesis-mc-simulations/hpc/v3
bash submit_glucose_v3_parallel.sh

# 3. Monitor
bjobs -w

# 4. Download results when done
cd hpc/infrastructure
./download_results.sh YOUR_DTU_ID
```

See [docs/HPC_DOCUMENTATION.md](docs/HPC_DOCUMENTATION.md) for detailed setup, SSH configuration, timing benchmarks, and troubleshooting.

---

## Key Findings

From the v3 full-spectrum sweep (Chapter 6 of thesis):

- Glucose produces a differential reflectance signal of ~0.1-0.6% ΔR/R for a 15 mM change (5 → 20 mM)
- **Scattering (optical clearing) dominates** the glucose signal at all wavelengths, 20-570x stronger than direct glucose absorption
- Strongest absolute signal |ΔP|: 1310-1330 nm (~58 µW at 1 W input)
- Strongest glucose absorption fingerprint: 1680-1720 nm (but still 9:1 scattering-dominated)
- Confounding factors (temperature, hydration, blood volume) remain the dominant obstacle

---

## Relationship to MCmatlab

This repository contains only the **simulation scripts** (model definitions, job orchestration, post-processing). The Monte Carlo engine itself ([MCmatlab](https://github.com/ankrh/MCmatlab)) is a separate dependency that must be installed alongside.

The scripts were developed against MCmatlab v4 (February 2026 snapshot). Key MCmatlab features used:
- Broadband (multi-wavelength) Monte Carlo
- Wavelength-dependent optical properties via function handles
- `combineModels` for multi-die LED sources
- Light collector for sensor-resolved reflectance

---

## License

MIT License. See [LICENSE](LICENSE).

---

## Citation

If you use this code, please cite both this repository and the underlying Monte Carlo engine:

```bibtex
@mastersthesis{Pandolfo2026,
  author  = {Pandolfo, Nicol\`{o}},
  title   = {Feasibility of Non-Invasive Glucose Monitoring Using a Miniaturised Optical Sensor},
  school  = {Technical University of Denmark},
  year    = {2026}
}

@software{MCmatlab,
  author  = {Hansen, Anders K.},
  title   = {MCmatlab},
  url     = {https://github.com/ankrh/MCmatlab}
}
```
