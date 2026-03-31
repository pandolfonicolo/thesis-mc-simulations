# Glucose v2 - Dual-Band Sweep

Exploration campaign: 102 wavelengths at 10 nm resolution, 3M photons per wavelength.

## Files

| File | Role | Runs on |
|------|------|---------|
| `config_glucose_v2.m` | Single source of truth for all parameters | HPC |
| `analysis_glucose_v2_worker.m` | Parallel worker: 3 MC sims for 1 wavelength | HPC |
| `analysis_glucose_v2_gather.m` | Combines per-λ results into `glucose_v2_results_Temple.mat` | HPC |
| `analysis_glucose_v2_plot.m` | Loads `.mat`, produces figures | Local |
| `submit_glucose_v2.sh` | LSF single-job submission (sequential fallback) | HPC |
| `submit_glucose_v2_parallel.sh` | LSF job array submission (102 parallel workers) | HPC |

## Parameters

| Parameter | Value |
|-----------|-------|
| Wavelengths | 700:10:1200 + 1400:10:1900 nm (102 total) |
| Photons/λ | 3 × 10⁶ |
| Body site | Temple (117.2 µm epidermis, 32.8% VAD) |
| Glucose range | 5 → 20 mM (ΔC = 15 mM) |
| Perturbations | +10% µ_a, -5% µ_s' |
| Memory/worker | 8 GB |
| Wall time/worker | 12 hours |

## Run

```bash
bash submit_glucose_v2_parallel.sh
```

## Output

`glucose_v2_results_Temple.mat` - contains R₀, L_dermis, S_musp, ΔR/R, ΔP for all wavelengths.
