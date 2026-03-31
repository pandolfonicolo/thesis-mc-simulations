# Interaction Studies

LED-tissue interaction simulations. Same LED sources as the [forward simulations](../forward/), but focused on the total energy coupling between emitter and tissue.

## Scripts

| Script | LED | Tissue optics |
|--------|-----|---------------|
| `interaction_epigap_ocl450.m` | EPIGAP OCL-450 (broadband 420-1100 nm) | Constant |
| `interaction_osram_sfh41847bs.m` | OSRAM SFH 4184 7BS (NIR ~950 nm) | Constant |
| `interaction_osram_sfh7014h.m` | ams-OSRAM SFH 7014H (4-die RGBIR) | Constant |
| `lambda_interaction_epigap_ocl450_shimojo_lambda.m` | EPIGAP OCL-450 | **Shimojo 2020 (λ-dependent)** |

## Notes

- These scripts are structurally identical to the forward simulations but may use different body sites or grid resolutions for specific interaction studies.
- The `lambda_interaction_*` variant demonstrates the effect of wavelength-dependent µ_a(λ), µ_s'(λ), and g(λ) on the fluence distribution, contrasting with the constant-optics version.
