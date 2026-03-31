# Simulations

Monte Carlo light-transport simulations using MCmatlab. Organised by simulation type.

## Subfolders

### [`forward/`](forward/)

Forward fluence-rate maps: how LED light distributes inside tissue. Four LED configurations with constant and wavelength-dependent optical properties. No detector, no glucose.

### [`interaction/`](interaction/)

LED-tissue interaction studies. Same LED configurations as forward simulations, focused on energy deposition characterisation. Includes Shimojo 2020 wavelength-dependent optics variant.

### [`reflectance/`](reflectance/)

Emitter + 1x1 mm sensor geometry. Reflected power vs. emitter-sensor gap (0-2.5 mm), with layer-resolved contributions (Air / Epidermis / Dermis). Three LED-specific scripts plus a generic flat-spectrum analysis.

### [`glucose/`](glucose/)

Local prototypes for glucose ΔR/R estimation via perturbation Monte Carlo. Two versions: absorption-only (v1) and absorption + scattering / optical clearing (v2). These are superseded by the production [HPC pipeline](../hpc/) for the thesis results.

## Common Elements

All scripts share:
- **Two-layer geometry**: Air (20 µm) → Epidermis (site-dependent) → Dermis (semi-infinite)
- **Selectable body site**: Ankle, Fingertip, External wrist, Internal wrist, Earlobe, Temple
- **OCT-derived thickness**: each site has a measured mean epidermal thickness from OCT
- **Self-contained**: geometry, media properties, and spectrum functions are defined at the bottom of each `.m` file

## Running

1. Ensure MCmatlab is on your MATLAB path (`addpath` to the MCmatlab root)
2. Open any `.m` file and run it (or call from the MATLAB command window)
3. MCmatlab will display geometry and fluence-rate plots automatically
