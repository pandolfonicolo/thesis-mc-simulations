# Dermal Optical Model — Absorption vs Scattering Comparison

## 1. Absorption Model

### 1.1 Dermal absorption coefficient (baseline)

$$\mu_a^{\text{derma}}(\lambda) = \underbrace{\text{VAD} \cdot \mu_a^{\text{blood}}(\lambda)}_{\text{hemoglobin}} + \underbrace{W \cdot \mu_a^{\text{water}}(\lambda)}_{\text{water}} + \underbrace{F \cdot \mu_a^{\text{fat}}(\lambda)}_{\text{lipids}} + \underbrace{\mu_a^{\text{baseline}}}_{\text{collagen}}$$

where:

| Parameter | Value | Description |
|-----------|-------|-------------|
| VAD | 0.02 | Blood volume fraction in dermis |
| SpO₂ | 0.97 | Oxygen saturation |
| W | 0.65 | Water volume fraction in dermis |
| F | 0.05 | Lipid volume fraction in dermis |
| $\mu_a^{\text{baseline}}$ | 0.1 cm⁻¹ | Residual absorption (collagen) |

Blood is a weighted mixture of oxygenated and deoxygenated hemoglobin:

$$\mu_a^{\text{blood}}(\lambda) = \text{SpO}_2 \cdot \mu_a^{\text{HbO}_2}(\lambda) + (1 - \text{SpO}_2) \cdot \mu_a^{\text{Hb}}(\lambda)$$

All chromophores ($\mu_a^{\text{HbO}_2}$, $\mu_a^{\text{Hb}}$, $\mu_a^{\text{water}}$, $\mu_a^{\text{fat}}$) are tabulated at discrete wavelength points and interpolated with `pchip`.

### 1.2 Glucose effect on absorption

Glucose adds a direct absorption term:

$$\mu_a^{\text{glu}}(\lambda) = \frac{C_{\text{glu}}}{1000} \cdot \varepsilon_{\text{glu}}(\lambda)$$

where $C_{\text{glu}}$ is the concentration in mM and $\varepsilon_{\text{glu}}(\lambda)$ is the molar extinction spectrum of glucose (tabulated, 29 points, 400–1800 nm).

The absorption change due to a concentration shift $\Delta C = C_{\text{high}} - C_{\text{low}} = 15$ mM is:

$$\Delta \mu_a^{\text{glu}}(\lambda) = \frac{\Delta C}{1000} \cdot \varepsilon_{\text{glu}}(\lambda)$$

### 1.3 MC absorption sensitivity

Two MC simulations are performed:
- **Run 1** (baseline): $\delta_{\mu_a} = 0$
- **Run 2** (perturbed): $\delta_{\mu_a} = +0.10$ (+10%)

The mean optical path length in the dermis is extracted from the perturbative response:

$$L_{\text{derma}}(\lambda) = \frac{-\ln\!\big(R_{\text{pert}} / R_{\text{base}}\big)}{\Delta \mu_{a,\text{pert}}}$$

where $\Delta \mu_{a,\text{pert}} = \delta_{\mu_a} \cdot \mu_a^{\text{derma}}(\lambda)$.

The relative reflectance change due to glucose (absorption channel) is:

$$\boxed{\frac{\Delta R_{\text{abs}}}{R}(\lambda) = -\Delta \mu_a^{\text{glu}}(\lambda) \cdot L_{\text{derma}}(\lambda)}$$

---

## 2. Scattering Model

### 2.1 Dermal reduced scattering coefficient (baseline)

$$\mu_s'^{\text{derma}}(\lambda) = \mu_{s,\text{tab}}'(\lambda)$$

where $\mu_{s,\text{tab}}'$ is an empirical table of 14 data points (405–1800 nm) interpolated with `pchip`, expressed in cm⁻¹.

The anisotropy factor is:

$$g(\lambda) = \min\!\Big(\max\!\big(0.62 + 0.00029\,\lambda,\; 0\big),\; 0.99\Big)$$

and the total scattering coefficient is:

$$\mu_s(\lambda) = \frac{\mu_s'(\lambda)}{1 - g(\lambda)}$$

**Note:** there is no Mie/Rayleigh decomposition — scattering is purely empirical tabulated data.

### 2.2 Glucose effect on scattering (optical clearing)

Glucose dissolved in interstitial fluid (ISF) raises its refractive index, reducing the mismatch with collagen fibers → less scattering:

$$\frac{\Delta \mu_s'}{\mu_s'}\bigg|_{\text{glu}} = \frac{-2 \, \alpha_{\text{glu}} \cdot \Delta C}{\Delta n_{\text{tissue}}}$$

| Parameter | Value | Description |
|-----------|-------|-------------|
| $\alpha_{\text{glu}}$ | $2.73 \times 10^{-5}$ RIU/mM | Glucose refractive index increment |
| $n_{\text{collagen}}$ | 1.47 | Refractive index of collagen fibers |
| $n_{\text{ISF}}$ | 1.35 | Refractive index of interstitial fluid |
| $\Delta n_{\text{tissue}}$ | 0.12 | $= n_{\text{collagen}} - n_{\text{ISF}}$ |
| $\Delta C$ | 15 mM | Concentration change (5 → 20 mM) |

Numerical result:

$$\frac{\Delta \mu_s'}{\mu_s'}\bigg|_{\text{glu}} = \frac{-2 \times 2.73 \times 10^{-5} \times 15}{0.12} = -0.00683 \quad (-0.68\%)$$

The absolute change is wavelength-dependent:

$$\Delta \mu_s'^{\text{glu}}(\lambda) = \mu_{s,\text{baseline}}'(\lambda) \cdot \frac{\Delta \mu_s'}{\mu_s'}\bigg|_{\text{glu}}$$

### 2.3 MC scattering sensitivity

Two MC simulations are performed:
- **Run 1** (baseline): $\delta_{\mu_s'} = 0$ (same as the absorption model)
- **Run 3** (perturbed): $\delta_{\mu_s'} = -0.05$ (−5%)

The logarithmic sensitivity of reflectance to scattering is:

$$S_{\mu_s'}(\lambda) = \frac{\ln\!\big(R_{\text{pert}} / R_{\text{base}}\big)}{\delta_{\mu_s'} / \mu_s'}$$

where $\delta_{\mu_s'}/\mu_s' = -0.05$.

The relative reflectance change due to glucose (scattering channel) is:

$$\boxed{\frac{\Delta R_{\text{scat}}}{R}(\lambda) = S_{\mu_s'}(\lambda) \cdot \frac{\Delta \mu_s'}{\mu_s'}\bigg|_{\text{glu}}}$$

---

## 3. Combined Model

### 3.1 Three MC simulations per wavelength

| Run | $\delta_{\mu_a}$ | $\delta_{\mu_s'}$ | Purpose |
|-----|---|---|---|
| 1 | 0 | 0 | Baseline $R_{\text{base}}$ |
| 2 | +0.10 | 0 | Absorption sensitivity → $L_{\text{derma}}$ |
| 3 | 0 | −0.05 | Scattering sensitivity → $S_{\mu_s'}$ |

The perturbation $\delta_{\mu_a}$ is applied to **all dermal chromophores** (blood, water, lipids, collagen) **except** glucose.

The perturbation $\delta_{\mu_s'}$ is applied to the **dermis only**; the epidermis remains unchanged.

### 3.2 Total glucose signal

$$\boxed{\frac{\Delta R}{R}\bigg|_{\text{tot}}(\lambda) = \underbrace{-\Delta \mu_a^{\text{glu}}(\lambda) \cdot L_{\text{derma}}(\lambda)}_{\text{direct glucose absorption}} + \underbrace{S_{\mu_s'}(\lambda) \cdot \frac{\Delta \mu_s'}{\mu_s'}\bigg|_{\text{glu}}}_{\text{optical clearing (index matching)}}}$$

### 3.3 Absolute power at the sensor

The baseline reflected power is:

$$P_{\text{refl}}(\lambda) = P_{\text{emit}} \cdot R_{\text{base}}(\lambda)$$

The absolute power changes per channel are:

$$\Delta P_{\text{abs}}(\lambda)   = P_{\text{emit}} \cdot R_{\text{base}}(\lambda) \cdot \frac{\Delta R_{\text{abs}}}{R}(\lambda)$$

$$\Delta P_{\text{scat}}(\lambda)  = P_{\text{emit}} \cdot R_{\text{base}}(\lambda) \cdot \frac{\Delta R_{\text{scat}}}{R}(\lambda)$$

$$\Delta P_{\text{tot}}(\lambda) = \Delta P_{\text{abs}}(\lambda) + \Delta P_{\text{scat}}(\lambda)$$

### 3.4 Physical interpretation

| Channel | Mechanism | Typical sign | Relative magnitude |
|---------|-----------|-------------|---------------------|
| **Absorption** | Glucose has intrinsic absorption bands (NIR overtone at ~960, 1050 nm; combination band at ~1550, 1700 nm). More glucose → more absorption → less reflected light | $\Delta R_{\text{abs}}/R < 0$ | Dominant at glucose absorption bands |
| **Scattering** | Glucose in ISF raises $n_{\text{ISF}}$, reducing $\Delta n$ with collagen → less scattering → light penetrates deeper → less reflected | $\Delta R_{\text{scat}}/R < 0$ | Broadband effect, uniform $-0.68\%$ on $\mu_s'$ but modulated by sensitivity $S_{\mu_s'}(\lambda)$ |
| **Total** | Sum of both channels | Generally negative | Both effects add up (same sign) |

### 3.5 Simulation parameter values

| Parameter | Value |
|-----------|-------|
| $P_{\text{emit}}$ | per emitter configuration |
| $\delta_{\mu_a}$ (perturbation) | +0.10 (+10%) |
| $\delta_{\mu_s'}$ (perturbation) | −0.05 (−5%) |
| $C_{\text{low}}$ | 5 mM |
| $C_{\text{high}}$ | 20 mM |
| $\Delta C$ | 15 mM |
| $\Delta \mu_s'/\mu_s'\|_{\text{glu}}$ | −0.683% |
| Body site | forearm |
| Photons per $\lambda$ (v2) | 3×10⁶ |
| Photons per $\lambda$ (v3) | 13×10⁶ |
