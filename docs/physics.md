# Physics & Radiobiology Model

## 1. Particle Transport (`transport_mod`, `geometry_mod`)

Alpha particles (`P_ALPHA = 4`) are tracked from their initial energy `src_E0` down to the kinetic energy cutoff `e_cut` (default `0.01 MeV` / 10 keV). Residual energy below `e_cut` is deposited locally in the current region.

### Step Control & Ray-Sphere Intersection
At every step, `dist_to_boundary` computes the exact distance `dbnd` to the nearest cytoplasm or nucleus boundary using a register-cached Structure-of-Arrays (SoA) geometry layout with bounding-sphere culling. The transport step `ds` is bounded by:

1. User maximum step `global_ds` (default `1.0e-4 cm` = `1.0 µm`)
2. Boundary crossing distance `dbnd + 1.0e-8 cm`
3. A 5% fractional energy-loss limit: `ds <= max(1.0e-6, 0.05 * E / S(E))`

Stopping power `S(E)` is interpolated from NIST ASTAR `.dedx` tables on a 1 keV grid (`1` to `250,000 keV`) and evaluated at the step midpoint energy `E_mid`.

### Bohr Energy-Loss Straggling (`physics_mod`)
When `use_straggling = 1`, step energy loss `dE` is sampled from a log-normal distribution matched to the Bohr straggling variance:

```text
var_bohr = 0.1569 * 4 * (Z_eff / A_eff) * rho_mat * ds    [MeV^2]
std_bohr = min(sqrt(var_bohr), 0.4 * dE_mean)
```

Capping `std_bohr` at 40% of `dE_mean` and using a log-normal transformation prevents unphysical negative energy losses. Random numbers are generated per thread via a fast 53-bit Xorshift64 generator (`rand_dbl`) paired with a cached Marsaglia polar Gaussian sampler.

### Dual-Medium Scoring
* **Cellular Absorbed Dose (`cellular_dosimetry.dat`):** Scored using the target medium stopping power (`dedx_file`) and density (`mat_rho`).
* **Water-Equivalent LET & Microdosimetry (`let_spectra.dat`, `microdosimetry_ydy_spectra.dat`, `radiobiology_rbe.dat`):** Scored using the unit-density liquid-water stopping power (`dedx_water_file`, `rho_w = 1.0 g/cm^3`) at the same step midpoint energy `E_mid`.

---

## 2. Built-In Microdosimetry Engine (`cac_sed`)

When `sed_db_file` is set to `internal`, `cac_sed_db()` precomputes a **60 × 200** liquid-water lineal-energy matrix `y*d(y|E)` before transport begins:

* **Energy grid:** 60 log-spaced alpha energies from `0.01 MeV` to `max(15.0, 1.1 * src_E0) MeV`.
* **Lineal energy grid:** 200 log-spaced bins from `1.0e-2` to `1.0e4 keV/µm`.
* **Radial dose profile (`sed_whk_d2`):** Implements the Waligorski–Hamm–Katz (WHK) radial dose distribution with Barkas effective charge `z_eff` and velocity-dependent delta-ray range parameters, normalized so that `2 * pi * Integral[D2(r) * r dr] = LET_water`.
* **Chord & impact-parameter integration:** Integrates the WHK radial dose over the spherical microdosimetric site of diameter `d` (mean chord length `l_mean = (2/3) * d`) across 80 direct-traversal impact parameters (`b <= R_d`) and 80 indirect delta-ray impact parameters (`R_d < b <= R_d + R_max`).
* **Site-restricted Bohr straggling (`sed_strag_bin`):** Convolves each impact-parameter energy deposition with a bin-integrated log-normal straggling distribution using the site-restricted parameter `delta2` and single-event water ionization threshold (`25 eV`).

> **Valid Range:** `cac_sed` is validated for site diameters `d` from `0.01 µm` (10 nm) to `2.0 µm`. Standard alpha-particle MKM uses `d = 0.5 µm`.

---

## 3. True y-Based MKM Radiobiology (`tally_mod`)

During transport, each energy deposition `dE_water` inside cell nucleus `i` accumulates log-interpolated energy weights `sed_wgt(:, i)`. After transport, cell `i`'s liquid-water spectrum `y*d(y)` is folded via `matmul(sed_ydy, sed_wgt(:, i)) / sum(sed_wgt(:, i))` and integrated:

```text
y_D = Integral[ y * (y*d(y)) d(ln y) ]
y*  = (y_0^2) * Integral[ (1 - exp(-(y / y_0)^2)) * (y*d(y) / y) d(ln y) ]
```

with saturation constant `y_0 = 150.0 keV/µm` and `rho_w = 1.0 g/cm^3`:

```text
z_1D        = (0.204 * y_D) / (rho_w * d^2)
z_1D*       = (0.204 * y*)  / (rho_w * d^2)
alpha_alpha = alpha_X + beta_X * z_1D*
S(D)        = exp(-alpha_alpha * D - beta_X * D^2)
```

Iso-survival Relative Biological Effectiveness (`RBE`) at reference dose `D` is solved analytically from the reference X-ray LQ curve:

```text
D_xray = (-alpha_X + sqrt(alpha_X^2 + 4 * beta_X * (alpha_alpha * D + beta_X * D^2))) / (2 * beta_X)
RBE    = D_xray / D
```

Single-event nuclear statistics are also computed from the target-medium specific energy `z_F`:

```text
Mean_Hits (lambda) = D / z_F
Prob_0_Hits P(0)   = exp(-lambda)
```