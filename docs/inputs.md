# Input Files and Formats

## 1. Main Simulation Script (`.i`)

The input file is plain text with whitespace-separated values. Blank lines and anything after `#` on a line are ignored by `read_next_valid_line`.

* **Spatial units:** `cm` (cell coordinates, radii, point source position, `global_ds`)
* **MKM domain diameter `d`:** `um`
* **Lineal energy parameters (`y0`, `y_D,X`):** `keV/um`
* **Particle energy units:** `MeV`

### Parameter Reference (24 Header Lines + N Cell Lines)

| Line | Variable | Description |
| :---: | :--- | :--- |
| 1 | `nps_total` | Total primary alpha histories (e.g., `100000` for quick tests, `2000000` to `40000000` for production runs). |
| 2 | `global_ds` | Maximum CSDA step length in `cm` (default `1.0e-4` = 1.0 um). |
| 3 | `e_cut` | Kinetic energy cutoff in `MeV` (default `0.01`). |
| 4 | `use_straggling` | `1` turns Bohr straggling on, `0` runs pure CSDA. |
| 5 | `max_tracks` | Number of particle histories written to `tracks.dat` (`0` turns track output off). |
| 6 | `out_dir` | Output directory name (created automatically with `mkdir -p`; avoid spaces). |
| 7 | `src_mode` | `1` = isotropic point source at `(src_x, src_y, src_z)`; `2` = uniform emission inside cell nuclei weighted by `Source_Probability`. |
| 8 | `src_E0` | Initial alpha kinetic energy in `MeV`. |
| 9 | `src_x src_y src_z` | 3D point source coordinates in `cm` (only used when `src_mode = 1`). |
| 10 | `dedx_file` | Path to target tissue stopping power table (`.dedx`). |
| 11 | `dedx_water_file` | Path to liquid-water stopping power table (`data/water_liquid.dedx`). |
| 12 | `sed_db_file` | `internal` for built-in `cac_sed`, or the path to an external water `y*d(y|E)` file. |
| 13 | `mat_rho` | Target medium density in `g/cm^3`. |
| 14 | `mat_Z_eff` | Target medium effective atomic number (for Bohr straggling). |
| 15 | `mat_A_eff` | Target medium effective mass number (for Bohr straggling). |
| 16 | `bio_domain_d` | Liquid-water MKM site diameter `d` in `um` (e.g., `0.600` for Sato et al. 2009 HSG). |
| 17 | `bio_target_dose` | Target colony-mean nuclear dose and iso-dose RBE reference dose `D` in `Gy` (default `2.0`). |
| 18 | `bio_alpha_x` | Reference photon linear LQ coefficient `alpha_X` in `Gy^-1` (e.g., `0.192`). |
| 19 | `bio_beta_x` | Reference photon quadratic LQ coefficient `beta_X` in `Gy^-2` (e.g., `0.050`). |
| 20 | `bio_y0` | MKM saturation parameter `y_0` in `keV/um` (e.g., `108.0` for Sato et al. 2009 HSG, or `150.0` for Kase et al. 2006). |
| 21 | `bio_yd_x` | Reference photon dose-mean lineal energy `y_D,X` in `keV/um` used to derive `alpha_0` (e.g., `4.04` for 200 kVp X-rays at `d = 0.600` um; set `0.0` only if `alpha_0 = alpha_X` is intended). |
| 22 | `SVG_PLOT_CHECK` | `1` saves native `.svg` plots, `0` disables SVG export. |
| 23 | `RENDER_PLOT_CHECK` | `1` opens interactive X11 windows, `0` disables windows (keep `0` on headless servers). |
| 24 | `num_cells` | Total number of cells `N` in the colony. |
| 25..24+N | Cell geometry rows | `ID  X(cm)  Y(cm)  Z(cm)  R_nuc(cm)  R_cyto(cm)  Source_Probability` |

### Minimal Example `inputs.i`

```text
# CyricAlphaCell Parameters
100000          # nps_total
1.0e-4          # global_ds (cm)
0.01            # e_cut (MeV)
1               # use_straggling (1=On, 0=Off)
500             # max_tracks to record in tracks.dat
output          # output directory

# Source Config
2                       # src_mode: 1 = Point, 2 = Nuclei
5.30                    # src_E0 (MeV)
0.0 0.0 0.0             # src_x, src_y, src_z (cm)
data/water_liquid.dedx  # target medium dE/dx
data/water_liquid.dedx  # liquid water dE/dx
internal                # internal = CAC SED, or external y*d(y|E) path
1.00                    # rho_mat (g/cm^3)
7.42                    # Z_eff
13.36                   # A_eff

# Radiobiology Parameters (MKM Model, Sato et al. 2009 HSG Reference)
0.600           # Bio domain diameter d (um)
2.0             # Target mean nuclear dose (Gy)
0.192           # Reference X-ray alpha_X (Gy^-1)
0.050           # Reference X-ray beta_X (Gy^-2)
108.0           # MKM saturation parameter y0 (keV/um)
4.04            # Reference photon y_D,X (keV/um)

# Plotting Options
1               # save SVG (1=On, 0=Off)
0               # render window (1=On, 0=Off)

# Cellular Colony Geometry
2               # num_cells
# ID   X(cm)        Y(cm)        Z(cm)        R_nuc(cm)   R_cyto(cm)  Source_Prob
1      0.00000e+0   0.00000e+0   0.00000e+0   5.00e-4     1.00e-3     1.0000
2      2.02000e-3   0.00000e+0   0.00000e+0   5.00e-4     1.00e-3     0.0000
```

---

## 2. Stopping Power Files (`.dedx`)

Stopping power tables are two-column ASCII files taken from the **NIST ASTAR** database:

```text
# Energy(MeV)   Total_Stopping_Power(MeV*cm^2/g)
0.001           124.5
0.010           312.8
...
```

Lines starting with `#` or letters are skipped automatically. `load_stopping_power` multiplies mass stopping power by `rho` (`mat_rho` for the target tissue and `1.0` for liquid water) to get linear stopping power in `MeV/cm`.

### ICRU-49 Tissue Presets

| Tissue | File | `rho_mat` (g/cm^3) | `Z_eff` | `A_eff` |
| :--- | :--- | :---: | :---: | :---: |
| Liquid Water | `data/water_liquid.dedx` | 1.00 | 7.42 | 13.36 |
| Skeletal Muscle / Tumor | `data/muscle_skeletal.dedx` | 1.04 | 7.42 | 13.50 |
| Adipose Tissue | `data/adipose_tissue.dedx` | 0.92 | 6.36 | 11.39 |

---

## 3. External SED Database Format (Optional)

If `sed_db_file` points to a file instead of `internal`, `load_sed_database` reads:

1. **Header line:** `sed_domain_d(um)  sed_nE  sed_nY` (must match `bio_domain_d` within `1e-4 um`).
2. **Energy grid:** `sed_nE` ascending alpha energies in `MeV`.
3. **Matrix (`sed_nY` rows):** `y_lo(keV/um)  y_hi(keV/um)  ydy(E_1)  ydy(E_2) ... ydy(E_nE)`.

Each energy column is automatically normalized so that `Integral[y*d(y)] d(ln y) = 1`.