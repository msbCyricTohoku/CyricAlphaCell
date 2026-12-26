# Physics and Radiobiology Model

## 1. Particle Transport (`transport_mod`, `geometry_mod`)

Alpha particles (`P_ALPHA = 4`) are tracked from their starting energy `src_E0` down to the kinetic energy cutoff `e_cut` (default `0.01 MeV`, or 10 keV). Any residual energy below `e_cut` is deposited locally in the current region.

### Step Control and Ray-Sphere Tracking
At each step, `dist_to_boundary` solves the analytical ray-sphere intersection equation to find the exact distance `dbnd` to the nearest cytoplasm or nucleus boundary. Cell coordinates and radii are stored in flat arrays (Structure-of-Arrays) and filtered with proximity culling, directional culling, and hierarchical containment (checking the nucleus only when the enclosing cytoplasm is hit).

The transport step `ds` is limited by:

1. User maximum step `global_ds` (default `1.0e-4 cm` = `1.0 um`)
2. Boundary crossing step `dbnd + 1.0e-8 cm`
3. A 5% fractional energy-loss cap: `ds <= max(1.0e-6, 0.05 * E / S(E))`

Stopping power `S(E)` is interpolated from NIST ASTAR `.dedx` tables on a 1 keV grid (`1` to `250,000 keV`) and evaluated at the step midpoint energy `E_mid`.

### Bohr Energy-Loss Straggling (`physics_mod`)
When `use_straggling = 1`, the step energy loss `dE` is sampled from a log-normal distribution matched to the Bohr straggling variance:

```text
var_bohr = 0.1569 * 4 * (Z_eff / A_eff) * rho_mat * ds    [MeV^2]
std_bohr = min(sqrt(var_bohr), 0.4 * dE_mean)
```

Capping `std_bohr` at 40% of `dE_mean` and sampling in log-space avoids unphysical negative energy losses. Each OpenMP thread uses its own 53-bit Xorshift64 random number generator (`rand_dbl`) paired with a cached Marsaglia polar Gaussian sampler.

### Dual-Medium Scoring
* **Cellular Absorbed Dose (`cellular_dosimetry.dat`):** Scored using the target tissue stopping power (`dedx_file`) and density (`mat_rho`).
* **Water-Equivalent LET and Microdosimetry (`let_spectra.dat`, `microdosimetry_ydy_spectra.dat`, `radiobiology_rbe.dat`):** Scored using unit-density liquid-water stopping power (`dedx_water_file`, `rho_w = 1.0 g/cm^3`) at the same midpoint energy `E_mid`.

---

## 2. Built-In Microdosimetry Engine (`cac_sed`)

When `sed_db_file` is set to `internal`, `cac_sed_db()` builds a **60 x 200** liquid-water lineal-energy table `y*d(y|E)` before particle transport starts:

* **Energy grid:** 60 log-spaced alpha energies from `0.01 MeV` to `max(15.0, 1.1 * src_E0) MeV`.
* **Lineal energy grid:** 200 log-spaced bins from `1.0e-2` to `1.0e4 keV/um`.
* **Radial dose profile (`sed_whk_d2`):** Uses the Waligorski, Hamm, and Katz (WHK) radial dose distribution with Barkas effective charge `z_eff` and velocity-dependent delta-ray range parameters, normalized so that `2 * pi * Integral[D2(r) * r dr] = LET_water`.
* **Chord and impact-parameter integration:** Integrates the WHK radial dose over the spherical microdosimetric site of diameter `d` (mean chord length `l_mean = (2/3) * d`) across 80 direct-hit impact parameters (`b <= R_d`) and 80 indirect delta-ray impact parameters (`R_d < b <= R_d + R_max`).
* **Site-restricted Bohr straggling (`sed_strag_bin`):** Convolves each impact-parameter deposit with a bin-integrated log-normal straggling distribution using the site-restricted parameter `delta2` and a `25 eV` water single-event threshold.

> **Valid Range:** `cac_sed` is validated for site diameters `d` from `0.01 um` (10 nm) to `2.0 um`. The default benchmark parameter set from Sato et al. (2009) for HSG cells uses `d = 0.600 um`.

---

## 3. Water y-Based MKM Radiobiology and Population Survival (`tally_mod`)

During transport, each liquid-water energy deposit `dE_water` inside cell nucleus `i` adds log-interpolated weights to `sed_wgt(:, i)`. After transport finishes, each hit cell's `y*d(y)` spectrum is folded as `matmul(sed_ydy, sed_wgt(:, i)) / sum(sed_wgt(:, i))` and integrated:

```text
y_D = Integral[ y * (y*d(y)) d(ln y) ]
y*  = (y_0^2) * Integral[ (1 - exp(-(y / y_0)^2)) * (y*d(y) / y) d(ln y) ]
```

where `y_0` (`bio_y0`) is the user-supplied saturation parameter and `rho_w = 1.0 g/cm^3`.

### Zero-LET Intercept (`alpha_0`) and Cell-Specific `alpha_MKM`
Instead of assuming `alpha_0 = alpha_X`, C.A.C derives `alpha_0` from the user's reference photon dose-mean lineal energy `y_D,X` (`bio_yd_x`):

```text
z_1D,X  = (0.204 * y_D,X) / (rho_w * d^2)
alpha_0 = alpha_X - beta_X * z_1D,X
```

For each cell `i`, the domain dose-mean specific energies and MKM linear radiosensitivity are:

```text
z_1D,i   = (0.204 * y_D,i) / (rho_w * d^2)
z_1D,i*  = (0.204 * y_i*)  / (rho_w * d^2)
alpha_i  = alpha_0 + beta_X * z_1D,i*
```

### Cell-Specific Nuclear Dose Scaling and Population Survival
To account for cell-to-cell dose heterogeneity across a colony, C.A.C calculates the arithmetic mean nuclear dose per source particle across all `N` modeled cells (`D_all_CAC`) and scales every cell by the same factor so that the colony-mean nuclear dose equals `D_target` (`bio_target_dose`, e.g., `2.0 Gy`):

```text
D_all_CAC = (1 / N) * Sum[ D_i_CAC ]
D_i       = D_i_CAC * (D_target / D_all_CAC)
S_i       = exp(-alpha_i * D_i - beta_X * D_i^2)
S_pop     = (1 / N) * Sum[ S_i ]
```

Unhit cells have `D_i = 0` and `S_i = 1.0`, and are included in both `D_all_CAC` and `S_pop`.

### Iso-Dose RBE and Whole-Nucleus Hit Statistics
For comparing radiation quality across cells at a common dose, C.A.C also evaluates the iso-dose surviving fraction `S_iso(D_target)` and iso-survival `RBE` against the reference photon LQ curve:

```text
ln_s   = alpha_i * D_target + beta_X * D_target^2
D_xray = (-alpha_X + sqrt(alpha_X^2 + 4 * beta_X * ln_s)) / (2 * beta_X)
RBE    = D_xray / D_target
```

Whole-nucleus single-event statistics are also reported from the target-medium specific energy `z_F` and `z_1D_nuc`:

```text
Mean_Hits (lambda) = D_target / z_F
Prob_0_Hits P(0)   = exp(-lambda)
Prob_1_Hit  P(1)   = lambda * exp(-lambda)
Hit_Frac           = 1 - P(0)
Hits_per_Gy        = 1 / z_F
```