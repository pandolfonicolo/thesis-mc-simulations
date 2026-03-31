# Glucose v3 - Full-Spectrum Sweep (Main Results)

Production campaign: 1401 wavelengths at 1 nm resolution, 13M photons per wavelength. **This is the primary dataset for the thesis (Chapters 6-7).**

## Files

| File | Role | Runs on |
|------|------|---------|
| `config_glucose_v3.m` | Single source of truth for all parameters | HPC |
| `analysis_glucose_v3_worker.m` | Parallel worker: 3 MC sims for 1 wavelength | HPC |
| `analysis_glucose_v3_gather.m` | Combines per-λ results into `glucose_v3_results_Temple.mat` | HPC |
| `analysis_glucose_v3_plot.m` | Loads `.mat`, produces figures | Local |
| `submit_glucose_v3_parallel.sh` | LSF job array submission (2 arrays: [1-1000] + [1001-1401]) | HPC |

## Parameters

| Parameter | Value |
|-----------|-------|
| Wavelengths | 400:1:1800 nm (1401 total, 1 nm step) |
| Photons/λ | 13 × 10⁶ |
| Body site | Temple (117.2 µm epidermis, 32.8% VAD) |
| SpO₂ | 0.65 |
| Glucose range | 5 → 20 mM (ΔC = 15 mM) |
| Perturbations | +10% µ_a, -5% µ_s' |
| Memory/worker | 4 GB |
| Wall time/worker | 15 hours |

## Notes

- LSF has a max job-array index of 1000, so the submission script splits into two arrays: [1-1000] and [1001-1401]
- The gather job has a dependency on both arrays completing
- 4.3x more photons than v2, giving ~2.1x SNR improvement
- Full visible-to-SWIR coverage reveals the complete spectral landscape

## Run

```bash
bash submit_glucose_v3_parallel.sh
```

## Output

`glucose_v3_results_Temple.mat` - contains R₀, L_dermis, S_musp, ΔR/R, ΔP for all 1401 wavelengths.
