# Glucose Sensing Feasibility - Local Prototypes

Perturbation-based Monte Carlo approach to estimate the differential reflectance signal caused by glucose concentration changes in skin.

These scripts run **locally** (single MATLAB session) and served as prototypes for the production HPC simulations in [`../../hpc/`](../../hpc/).

## Method

Instead of running two expensive MC simulations at different glucose concentrations (noisy subtraction), we use a **perturbation approach**:

1. Run baseline MC → R₀(λ)
2. Run perturbed MC (small δµ_a or δµ_s' in dermis) → R_pert(λ)
3. Extract sensitivity from the ratio R_pert / R₀
4. Analytically compute ΔR/R for any glucose concentration change

This eliminates MC noise from the glucose signal and allows sweeping glucose levels without re-running simulations.

## Scripts

### `analysis_glucose_absorption.m` - Absorption only (v1)

- **Channels:** Absorption perturbation only (2 MC runs per λ)
- **Wavelengths:** 400-1800 nm at 10 nm steps
- **Method:** Extracts mean optical path length ⟨L_dermis⟩(λ) from a +10% µ_a perturbation, then computes ΔR/R = -Δµ_a_glucose · L_dermis
- **Glucose absorption bands:** ~960 nm (O-H 2nd overtone), ~1050 nm (C-H combination), ~1550 nm (C-H 1st overtone), ~1700 nm (C-H 1st overtone)
- **Limitation:** Does not account for the scattering effect of glucose (optical clearing)

### `analysis_glucose_full.m` - Absorption + scattering (v2)

- **Channels:** Absorption + scattering perturbation (3 MC runs per λ)
- **Wavelengths:** Dual-band (700-1200 + 1400-1900 nm, 10 nm)
- **Method:** Adds a scattering sensitivity channel using a -5% µ_s' perturbation. The glucose-induced refractive index change reduces dermis scattering (optical clearing effect, Larin 2002).
- **Status:** Superseded by HPC parallel version

## Relationship to HPC Versions

| | Local prototypes (this folder) | HPC production ([`../../hpc/`](../../hpc/)) |
|---|---|---|
| Execution | Single MATLAB session | LSF job arrays (102-1401 parallel workers) |
| Photons | 3M/λ | 3M (v2) / 13M (v3) |
| Resolution | 10 nm | 10 nm (v2) / 1 nm (v3) |
| Physics | Same tissue model | Same tissue model |

See [`../../docs/OPTICAL_MODEL_COMPARISON.md`](../../docs/OPTICAL_MODEL_COMPARISON.md) for the full mathematical derivation of the absorption and scattering channels.
