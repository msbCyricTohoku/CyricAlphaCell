# Output Data and Native Plots

All output files are written into the folder set by `out_dir`.

## 1. Numerical Data Files (`.dat`)

### `cellular_dosimetry.dat`
Macroscopic cellular absorbed dose per source alpha history (evaluated in the target medium `mat_rho`) along with relative 1-sigma statistical errors and track traversal counts:

```text
# Cell_ID  Nuc_Dose(Gy)  Nuc_Err(Frac)  Cyto_Dose(Gy)  Cyto_Err(Frac)  Nuc_Trks  Cyto_Trks
```

### `radiobiology_rbe.dat`
Per-cell microdosimetry, whole-nucleus hit statistics, iso-dose RBE, scaled nuclear dose, and cell-specific survival written for all `N` modeled cells (unhit cells are included with `D_scaled = 0` and `Surv_Cell = 1.0`). The two header lines record the MKM parameters, derived `alpha_0`, colony-mean nuclear dose per source particle (`Mean_Nuc_Dose_Per_Src`), and population surviving fraction (`S_pop`):

```text
# Target Mean Dose =  2.00 Gy | X-ray: a_X= 0.192, b= 0.050, y_DX=  4.04 -> a_0= 0.0775 | MKM Water (d= 0.600 um, y0=108.0 keV/um)
# Mean_Nuc_Dose_Per_Src(Gy) =   ... | Population_Surv_Frac (S_pop) =   ...
# Cell_ID  z_F(Gy)  z_1D(Gy)  LET_D_w(keV/um)  Mean_Hits  Prob_0_Hits  Surv_Frac  RBE  y_D(keV/um)  y_star(keV/um)  z_1D_nuc(Gy)  Prob_1_Hit  Hit_Frac  Hits_per_Gy  alpha_MKM  D_scaled(Gy)  Surv_Cell
```

* `Surv_Frac` and `RBE` are evaluated at uniform `D_target` (iso-dose radiation quality comparison).
* `D_scaled(Gy)` and `Surv_Cell` are the cell-specific scaled nuclear dose `D_i` and surviving fraction `S_i` used to compute `S_pop`.

### `microdosimetry_ydy_spectra.dat`
Folded liquid-water lineal energy spectrum `y*d(y)` for every cell (`sed_nY` rows):

```text
# y(keV/um)  Cell_1_yd(y)  Cell_2_yd(y)  Cell_3_yd(y) ...
```

### `let_spectra.dat`
Dose-averaged liquid-water LET spectrum (`300` bins from `0` to `300 keV/um`, normalized per bin width and per source history):

```text
# LET_water(keV/um)  Cell_1_Dose  Cell_2_Dose  Cell_3_Dose ...
```

### `tracks.dat`
3D trajectory points for the first `max_tracks` histories (a blank line separates tracks):

```text
parent_id   gen   ptype   x(cm)   y(cm)   z(cm)   E(MeV)
```

---

## 2. Native Vector Figures (`*.svg`)

When `SVG_PLOT_CHECK = 1` (and `cac.bin` is compiled with X11 support), `cacplotter` exports **9 vector SVG figures** using a colorblind-safe palette and depth-sorted 3D projections. For multi-cell lineal-energy spectra, up to 6 representative radial shells are picked automatically (`SELECT_REP_CELLS`).

| Filename | Description |
| :--- | :--- |
| `cell_dosimetry_results.svg` | Nucleus and cytoplasm absorbed dose per history with +/- 1 sigma error bars. |
| `cell_hit_results.svg` | Nucleus and cytoplasm track traversal counts per cell. |
| `microdosimetry_ydy_spectra.svg` | Equal-area `y*d(y)` vs `log10(y)` spectra in liquid water for representative shells. |
| `yD_water.svg` | Dose-mean lineal energy `y_D` (keV/um) in liquid water per cell. |
| `y_star_water.svg` | Saturation-corrected lineal energy `y*` (keV/um) in water per cell. |
| `cell_survival_pop.svg` | Cell-specific surviving fraction `S_i` at scaled nuclear doses `D_i` with a dashed line showing colony population survival `S_pop`. |
| `rbe.svg` | Iso-dose RBE per cell at uniform `D_target` using derived `alpha_0`. |
| `colony_survival_map_2d.svg` | 2D XY midplane colony geometry colored by cell-specific survival `S_i`, overlaid with alpha tracks. |
| `colony_structure_3d.svg` | Depth-sorted 3D cellular colony geometry with cytoplasm shells, source markers, and alpha tracks. |