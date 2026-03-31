# Forward Simulations

Monte Carlo simulations of LED illumination on a two-layer skin model, producing spatial fluence-rate maps inside the tissue volume. No sensor, no glucose - these scripts study **how light distributes** through epidermis and dermis under different source configurations.

## Scripts

| Script | LED | Spectrum | Tissue optics |
|--------|-----|----------|---------------|
| `sim_epigap_ocl450.m` | EPIGAP OSA OCL-450 GIR-X-T (broadband) | 420-1100 nm, 3 Gaussians + constant | Constant µ_a, µ_s, g per layer |
| `sim_epigap_ocl450_lambda.m` | EPIGAP OSA OCL-450 | 420-1100 nm | **Wavelength-dependent** (Shimojo 2020) |
| `sim_osram_sfh4184.m` | OSRAM SFH 4184 7BS (NIR) | 850-1050 nm, Gaussian at 950 nm | Constant |
| `sim_osram_sfh7014h.m` | ams-OSRAM SFH 7014H (4-die RGBIR) | 400-1000 nm, 4 Gaussian channels | Constant, `combineModels` for 4 dies |

## Key Differences

- **Constant vs. λ-dependent optics**: `sim_epigap_ocl450.m` uses fixed µ_a/µ_s values; `sim_epigap_ocl450_lambda.m` uses Shimojo 2020 tabulated data with pchip interpolation. Comparing these two shows the impact of accurate spectral tissue properties on broadband simulations.
- **Single-die vs. multi-die**: `sim_osram_sfh7014h.m` models four spatially separated LED dies (B/G/R/IR) with independent spectra and positions, combined via MCmatlab's `combineModels`.

## Purpose

These simulations establish how deeply each LED's light penetrates into skin and how the fluence distributes across layers. This directly informs the choice of source and geometry for the reflectance sensor and glucose sensing studies.
