# Reflectance Sensor Studies

Estimate the **reflected optical power** collected by a 1x1 mm photodetector placed at varying lateral distances from an LED emitter on skin.

## Scripts

### LED-specific reflectance simulations

| Script | LED | Spectrum | Radiant flux |
|--------|-----|----------|-------------|
| `sim_reflectance_epigap_ocl450.m` | EPIGAP OSA OCL-450 | 420-1100 nm (broadband) | 173 mW |
| `sim_reflectance_gw_vjlpe1.m` | ams-OSRAM GW VJLPE1.CM (OSLON Pure 1010) | 350-800 nm (white) | 267 mW |
| `sim_reflectance_kw_cwlpm3.m` | ams-OSRAM KW CWLPM3.TK | 350-800 nm (white) | 1.54 W |

All three use wavelength-dependent tissue optics (Shimojo 2020) and sweep the emitter-sensor gap.

### Generic source analysis

| Script | Purpose |
|--------|---------|
| `analysis_reflectance.m` | LED-independent study with flat broadband spectrum at 1 W. Results = fraction of emitted power. Includes VAD-weighted dermis absorption (Jacques 2013). |
| `run_gap_sweep.m` | Batch wrapper: runs `analysis_reflectance.m` and copies results for downstream use. |

## Outputs

Each script produces:
1. **Reflected power fraction vs. gap distance** (0-2.5 mm)
2. **Layer contribution bar chart** (Air / Epidermis / Dermis origin of collected photons)

## Purpose

These studies determine the optimal emitter-sensor separation and quantify baseline reflected power levels. Baseline reflectance R₀(λ) at a given gap is the denominator in all ΔR/R calculations used by the glucose sensing pipeline.
