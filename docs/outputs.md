# Output Data & Native Plots

All output files are written into the directory specified by `out_dir`.

## 1. Numerical Data Files (`.dat`)

### `cellular_dosimetry.dat`
Macroscopic cellular absorbed dose per source alpha history (evaluated in the target medium `mat_rho`) and traversal counts:

```text
# Cell_ID  Nuc_Dose(Gy)  Nuc_Err(Frac)  Cyto_Dose(Gy)  Cyto_Err(Frac)  Nuc_Trks  Cyto_Trks
```

### `radiobiology_rbe.dat`
Per-cell microdosimetry and water `y`-based MKM radiobiology (written for all cells with `hit_events_nuc > 0`):

```text
# Cell_ID  z_F(Gy)  z_1D(Gy)  LET_D_w(keV/um)  Mean_Hits  Prob_0_Hits  Surv_Frac  RBE  y_D(keV/um)  y_star(keV/um)
```

### `microdosimetry_ydy_spectra.dat`
Folded liquid-water lineal energy spectrum `y*d(y)` for every cell (`sed_nY` rows):

```text
# y(keV/um)  Cell_1_yd(y)  Cell_2_yd(y)  Cell_3_yd(y) ...
```

### `let_spectra.dat`
Dose-averaged liquid-water LET spectrum (`300` bins from `0` to `300 keV/µm`, normalized per bin width and per history):

```text
# LET_water(keV/um)  Cell_1_Dose  Cell_2_Dose  Cell_3_Dose ...
```

### `tracks.dat`
3D trajectory coordinates for the first `max_tracks` histories (blank line separates tracks):

```text
parent_id   gen   ptype   x(cm)   y(cm)   z(cm)   E(MeV)
```

---

## 2. Native Vector Figures (`*.svg`)

When `SVG_PLOT_CHECK = 1` (and built with X11 support), `cacplotter` automatically exports **19 publication-ready SVG figures** using a colorblind-safe palette and depth-sorted 3D projections. For multi-cell spectra, up to 6 representative radial shells are automatically selected (`SELECT_REP_CELLS`).

| Filename | Description |
| :--- | :--- |
| `cell_dosimetry_results.svg` | Nucleus & cytoplasm absorbed dose per history with ±1σ error bars. |
| `cell_hit_results.svg` | Nucleus & cytoplasm track traversal counts per cell. |
| `let_spectra_all.svg` | Water dose-averaged LET spectra for representative radial shells. |
| `zF.svg` | Frequency-mean nuclear specific energy `z_F` (Gy) per cell. |
| `zD.svg` | Water domain dose-mean specific energy `z_1D` (Gy) per cell. |
| `yD_water.svg` | Dose-mean lineal energy `y_D` (keV/µm) in liquid water per cell. |
| `y_star_water.svg` | Saturation-corrected lineal energy `y*` (keV/µm) in water per cell. |
| `LET_D.svg` | Dose-averaged LET in water `LET_D,w` (keV/µm) per cell. |
| `mean_hits.svg` | Mean nuclear traversals `lambda = D / z_F` at target dose. |
| `prob_0_hits.svg` | Poisson zero-hit probability `P(0) = exp(-D / z_F)` per cell. |
| `surv_frac.svg` | MKM surviving fraction `S(D)` at reference target dose. |
| `rbe.svg` | Iso-survival RBE at reference target dose per cell. |
| `microdosimetry_dy_spectra_all.svg` | Log-log dose probability density `d(y)` in liquid water. |
| `microdosimetry_ydy_spectra.svg` | ICRU-36 equal-area `y*d(y)` vs `log10(y)` spectra in water. |
| `survival_curves.svg` | Clonogenic survival curves `S(D)` vs reference X-ray curve. |
| `crossfire_survival.svg` | Colony cross-fire survival vs cumulative source alpha decays `N_alpha`. |
| `rbe_vs_yd_overkill.svg` | MKM RBE vs `y_D` saturation/overkill curve with colony shell overlay. |
| `colony_rbe_map_2d.svg` | 2D XY midplane colony map colored by MKM RBE (plasma colormap) + tracks. |
| `colony_structure_3d.svg` | Depth-sorted 3D cellular architecture with cytoplasm shells & alpha tracks. |