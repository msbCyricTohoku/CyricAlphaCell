# Input Files & Formats

## 1. Main Simulation Script (`.i` — v1.0.1)

The input script is whitespace-separated. Blank lines and anything following `#` on a line are ignored by `read_next_valid_line`.

* **Spatial units:** `cm` (coordinates, radii, `global_ds`)
* **MKM domain diameter `d`:** `µm`
* **Energy units:** `MeV`

### Parameter Reference (22 Header Lines + N Cell Lines)

| Line | Variable | Description |
| :---: | :--- | :--- |
| 1 | `nps_total` | Total primary alpha histories (e.g., `100000` test, `2000000`–`40000000` production). |
| 2 | `global_ds` | Max CSDA step size in `cm` (default `1.0e-4` = 1.0 µm). |
| 3 | `e_cut` | Kinetic energy cutoff in `MeV` (default `0.01`). |
| 4 | `use_straggling` | `1` = Bohr straggling On, `0` = pure CSDA. |
| 5 | `max_tracks` | Number of histories written to `tracks.dat` (`0` disables track output). |
| 6 | `out_dir` | Output directory name (created automatically via `mkdir -p`; no spaces). |
| 7 | `src_mode` | `1` = Isotropic point source at `(src_x, src_y, src_z)`; `2` = Uniform volumetric emission inside cell nuclei weighted by `Source_Probability`. |
| 8 | `src_E0` | Initial alpha kinetic energy in `MeV`. |
| 9 | `src_x src_y src_z` | 3D point source coordinates in `cm` (used when `src_mode = 1`). |
| 10 | `dedx_file` | Path to target tissue stopping power table (`.dedx`). |
| 11 | `dedx_water_file` | Path to liquid-water stopping power table (`data/water_liquid.dedx`). |
| 12 | `sed_db_file` | `internal` for built-in `cac_sed`, or path to an external water `y*d(y|E)` file. |
| 13 | `mat_rho` | Target medium density in `g/cm^3`. |
| 14 | `mat_Z_eff` | Target medium effective atomic number (for Bohr straggling). |
| 15 | `mat_A_eff` | Target medium effective mass number (for Bohr straggling). |
| 16 | `bio_domain_d` | Liquid-water MKM site diameter `d` in `µm` (standard `0.5`). |
| 17 | `bio_target_dose` | Reference macroscopic dose `D` in `Gy` (default `2.0`). |
| 18 | `bio_alpha_x` | Reference X-ray linear LQ coefficient `alpha_X` (`Gy^-1`). |
| 19 | `bio_beta_x` | Reference X-ray quadratic LQ coefficient `beta_X` (`Gy^-2`). |
| 20 | `SVG_PLOT_CHECK` | `1` = Export native `.svg` plots, `0` = Off. |
| 21 | `RENDER_PLOT_CHECK` | `1` = Open interactive X11 windows, `0` = Off (keep `0` on headless servers). |
| 22 | `num_cells` | Number of cells `N` in the colony. |
| 23..22+N | Cell geometry rows | `ID  X(cm)  Y(cm)  Z(cm)  R_nuc(cm)  R_cyto(cm)  Source_Probability` |

### Minimal Example `inputs.i`

```text
#--- CyricAlphaCell Parameters (v1.0.1) ---
100000          # nps_total
1.0e-4          # global_ds (cm)
0.01            # e_cut (MeV)
1               # use_straggling (1=On, 0=Off)
500             # max_tracks to record in tracks.dat
output          # output directory

#--- Source Config ---
2                       # src_mode: 1 = Point, 2 = Nuclei
5.30                    # src_E0 (MeV)
0.0 0.0 0.0             # src_x, src_y, src_z (cm)
data/water_liquid.dedx  # target medium dE/dx
data/water_liquid.dedx  # liquid water dE/dx
internal                # internal=CAC SED, or external y*d(y|E) path
1.00                    # rho_mat (g/cm^3)
7.42                    # Z_eff
13.36                   # A_eff

#--- Radiobiology Parameters (MKM Model) ---
0.5             # Bio domain diameter d (um)
2.0             # Reference Target Dose (Gy)
0.18            # Reference X-ray alpha (Gy^-1)
0.02            # Reference X-ray beta (Gy^-2)

#--- Plotting Option ---
1               # save SVG (1=On, 0=Off)
0               # render window (1=On, 0=Off)

#--- Cellular Colony Geometry ---
2               # num_cells
# ID   X(cm)        Y(cm)        Z(cm)        R_nuc(cm)   R_cyto(cm)  Source_Prob
1      0.00000e+0   0.00000e+0   0.00000e+0   5.00e-4     1.00e-3     1.0000
2      2.02000e-3   0.00000e+0   0.00000e+0   5.00e-4     1.00e-3     0.0000
```

---

## 2. Stopping Power Files (`.dedx`)

Two-column ASCII tables taken from the **NIST ASTAR** database:

```text
# Energy(MeV)   Total_Stopping_Power(MeV*cm^2/g)
0.001           124.5
0.010           312.8
...
```

Lines starting with `#` or alphabetic header characters are skipped automatically. `load_stopping_power` multiplies mass stopping power by `rho` (`mat_rho` for tissue, `1.0` for water) to obtain linear stopping power in `MeV/cm`.

### ICRU-49 Tissue Presets

| Tissue | File | `rho_mat` (g/cm³) | `Z_eff` | `A_eff` |
| :--- | :--- | :---: | :---: | :---: |
| Liquid Water | `data/water_liquid.dedx` | 1.00 | 7.42 | 13.36 |
| Skeletal Muscle / Tumor | `data/muscle_skeletal.dedx` | 1.04 | 7.42 | 13.50 |
| Adipose Tissue | `data/adipose_tissue.dedx` | 0.92 | 6.36 | 11.39 |

---

## 3. External SED Database Format (Optional)

If `sed_db_file` is set to a file path instead of `internal`, `load_sed_database` expects:

1. **Header line:** `sed_domain_d(um)  sed_nE  sed_nY` (must match `bio_domain_d` within `1e-4 µm`).
2. **Energy grid:** `sed_nE` ascending alpha energies in `MeV`.
3. **Matrix (`sed_nY` rows):** `y_lo(keV/um)  y_hi(keV/um)  ydy(E_1)  ydy(E_2) ... ydy(E_nE)`.

Each energy column is automatically normalized so that `Integral[y*d(y)] d(ln y) = 1`.