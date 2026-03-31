# Utils

## `props.m`

Reference function that returns wavelength-dependent optical properties (absorption coefficient µ\_a, scattering coefficient µ\_s, anisotropy g, refractive index n) for common tissue chromophores and media. Based on Shimojo 2020 data.

Used by all simulation scripts to define the tissue model layers. Called as:

```matlab
p = props('dermis', lambda_nm);
% Returns struct with fields: mua, mus, g, n
```

Source: Shimojo et al. (2020), optical property compilation for skin tissue modelling.
