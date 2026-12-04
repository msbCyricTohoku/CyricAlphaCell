```text
===============================================================================
  ___        _       _  _      _          ___     _ _  
 / __|_  _ _(_)__   /_\  | |_ __| |_  __ _ / __|___| | | 
| (__| || | '_/ _| / _ \ | | '_ \ ' \/ _` | (__/ -_) | | 
 \___|\_, |_| \__|/_/ \_\|_| .__/_||_\__,_|\___\___|_|_| 
      |__/                 |_|                           

 CyricAlphaCell (C.A.C) - Version 1.0.1
 Cellular Alpha Microdosimetry Monte Carlo Framework
===============================================================================
```

[![Documentation Status](https://readthedocs.org/projects/cyricalphacell/badge/?version=latest)](https://cyricalphacell.readthedocs.io/en/latest/?badge=latest)
[![C.A.C Studio](https://img.shields.io/badge/GUI-CAC_Studio-e11d48)](https://msbcyrictohoku.github.io/CyricAlphaCell/)
[![License: GPL v3](https://img.shields.io/badge/License-GPLv3-blue.svg)](https://www.gnu.org/licenses/gpl-3.0)

**Developers:** Mehrdad S. Beni & Hiroshi Watabe  
**Institution:** RARiS (formerly CYRIC) Nuclear Lab, Tohoku University, Sendai, Japan  
**Documentation:** https://cyricalphacell.readthedocs.io/en/latest/  
**Web Input Designer (C.A.C Studio):** https://msbcyrictohoku.github.io/CyricAlphaCell/

---

## Overview

CyricAlphaCell (C.A.C) is a high-performance, OpenMP-accelerated Monte Carlo track-structure framework written in modern Fortran for 3D cellular alpha-particle dosimetry, liquid-water microdosimetry, and radiobiological survival modeling.

Using the Continuous-Slowing-Down Approximation (CSDA) with bounded log-normal Bohr energy-loss straggling, C.A.C computes:

- **Cellular Dosimetry:** Macroscopic self-dose, cross-fire absorbed dose, and traversal counts per nucleus and cytoplasm in the target tissue medium.
- **Dual-Medium Microdosimetry:** Dose-averaged LET (`LET_D,w`) and lineal-energy distributions `y*d(y)` evaluated strictly in unit-density liquid water (`1.0 g/cm^3`) for direct comparison with PHITS and Geant4-DNA.
- **Built-In SED Engine (`cac_sed`):** On-the-fly liquid-water `y*d(y|E)` kernel generation (WHK radial dose profile + site-restricted Bohr straggling, validated across `0.01-2.0 um`), with optional external `[T-SED]` lookup table support.
- **Radiobiology (True y-Based MKM):** Per-cell `z_F`, `z_1D`, `y_D`, `y*`, Poisson zero-hit probability `P(0)`, surviving fraction `S(D)`, and Relative Biological Effectiveness (`RBE`).
- **Native Plotting (`cacplotter`):** Automatic export of 19 publication-ready vector `.svg` figures directly from Fortran with optional interactive X11 display.

For full physics derivations, parameter tables, and output specifications, see the [official documentation](https://cyricalphacell.readthedocs.io/en/latest/).

---

## Interactive Input Designer (C.A.C Studio)

Configure simulation parameters, build 2D/3D cell colonies, and export validated v1.0.1 `.i` scripts directly in your browser without writing geometry files by hand:

**Launch C.A.C Studio:** https://msbcyrictohoku.github.io/CyricAlphaCell/

- Interactive 2D (`XY`, `XZ`, `YZ`) and `3D Orbit` views with interior plane slicing
- Built-in non-overlapping colony generators (2D hex, square, ring, line; 3D HCP spheroid, cubic lattice)
- Real-time 3D overlap guard enforcing disjoint cytoplasm spheres
- Built-in benchmark cases (Ac-225 tumor spheroid, Po-214 bronchial wall, Po-210 adipocyte-stem niche) and drag-and-drop `.i` import/upgrade

---

## Quick Start

### 1. Prerequisites

- Fortran compiler with OpenMP support (e.g., `gfortran`)
- `cmake` (>= 3.20) and `make`
- X11 development libraries *(optional, required only for `cacplotter` SVG/X11 output; e.g., `libx11-dev` on Debian/Ubuntu or `libX11-devel` on Fedora/RHEL)*

### 2. Build

```bash
git clone [https://github.com/msbcyrictohoku/CyricAlphaCell.git](https://github.com/msbcyrictohoku/CyricAlphaCell.git)
cd CyricAlphaCell
cmake -S . -B build
cmake --build build -j
```

To build on a headless server or HPC cluster without X11:

```bash
cmake -S . -B build -DENABLE_X11=OFF
cmake --build build -j
```

This produces the executable at `build/cac.bin`.

### 3. Run

Run from the repository root directory so relative paths to `data/*.dedx` resolve cleanly:

```bash
./build/cac.bin inputs.i
```

To specify the number of OpenMP CPU threads:

```bash
OMP_NUM_THREADS=8 ./build/cac.bin inputs.i
```

---

## Input File Format (`inputs.i` — v1.0.1)

Input files are whitespace-separated and ignore everything after `#` on each line. Spatial coordinates and radii are in **cm**, MKM domain diameter `d` is in **um**, and energies are in **MeV**. Cytoplasm spheres must not overlap in 3D, and `R_nuc` must be strictly less than `R_cyto`.

```text
#--- CyricAlphaCell Parameters (v1.0.1) ---
100000                  # nps_total
1.0e-4                  # global_ds (cm) -> 1.0 um max step
0.01                    # e_cut (MeV) -> 10 keV cutoff
1                       # use_straggling (1=On, 0=Off)
500                     # max_tracks to record in tracks.dat
output                  # output directory (no spaces)

#--- Source Config ---
2                       # src_mode: 1 = Point Source, 2 = Distributed inside Nuclei
5.30                    # src_E0 (MeV)
0.0 0.0 0.0             # src_x, src_y, src_z (cm, used when src_mode = 1)
data/water_liquid.dedx  # target medium dE/dx for transport & cellular dose
data/water_liquid.dedx  # liquid water dE/dx for LET_D,w & MKM
internal                # internal = built-in cac_sed, or path to external water y*d(y|E) table
1.00                    # rho_mat density (g/cm^3)
7.42                    # Z_eff effective atomic number
13.36                   # A_eff effective mass number

#--- Radiobiology Parameters (MKM Model) ---
0.5                     # Bio domain diameter d (um)
2.0                     # Reference Target Dose (Gy)
0.18                    # Reference X-ray alpha (Gy^-1)
0.02                    # Reference X-ray beta (Gy^-2)

#--- Plotting Option ---
1                       # save SVG (1=On, 0=Off)
0                       # render window (1=On, 0=Off; keep 0 on headless servers)

#--- Cellular Colony Geometry ---
3                       # num_cells
# ID    X(cm)          Y(cm)          Z(cm)          R_nuc(cm)     R_cyto(cm)    Source_Probability
1       0.00000e+0     0.00000e+0     0.00000e+0     5.00e-4       1.00e-3       1.0000
2      -1.00100e-3    -1.73378e-3     0.00000e+0     5.00e-4       1.00e-3       0.0000
3       1.00100e-3    -1.73378e-3     0.00000e+0     5.00e-4       1.00e-3       0.0000
```

### Included NIST ASTAR Stopping Power Tables (`data/`)

- `water_liquid.dedx`
- `muscle_skeletal.dedx`
- `adipose_tissue.dedx`
- `bone_cortical.dedx`
- `a150_tep.dedx`
- `air_dry.dedx`
- `polyethylene.dedx`
- `aluminum.dedx`
- `titanium.dedx`
- `lead.dedx`

---

## Output Files

All results are written to the configured `output directory`:

| File | Description |
| :--- | :--- |
| `cellular_dosimetry.dat` | Macroscopic absorbed dose, relative error, and hit counts per nucleus and cytoplasm (target medium) |
| `radiobiology_rbe.dat` | `z_F`, `z_1D`, `LET_D_w`, `Mean_Hits`, `Prob_0_Hits`, `Surv_Frac`, `RBE`, `y_D`, and `y_star` per cell |
| `microdosimetry_ydy_spectra.dat` | Folded liquid-water lineal-energy spectrum `y*d(y)` per cell |
| `let_spectra.dat` | Dose-averaged liquid-water LET spectrum per cell |
| `tracks.dat` | 3D XYZ track coordinate projections for up to `max_tracks` histories |
| `*.svg` | 19 native vector plots covering dosimetry, spectra, survival curves, RBE overkill, and 2D/3D colony maps (when `save SVG = 1`) |

---

## Core Physics Summary

- **Transport & Straggling:** Alpha particles are stepped through the target tissue via NIST ASTAR CSDA stopping powers with bounded log-normal Bohr straggling (`sigma_Bohr^2 = 4 * pi * z^2 * Z_eff * e^4 * N * ds`, clamped at `0.4 * dE_mean`).
- **Liquid-Water Microdosimetry (`cac_sed`):** Integrates the WHK radial dose profile over spherical site chords with site-restricted Bohr straggling to obtain `y*d(y)`, `y_D`, and saturation-corrected `y*` (`y_0 = 150 keV/um`, `rho_w = 1.0 g/cm^3`).
- **MKM Survival & RBE:**
  ```text
  z_1D  = (0.204 * y_D) / (rho_w * d^2)
  z_1D* = (0.204 * y*)  / (rho_w * d^2)
  alpha = alpha_X + beta_X * z_1D*
  S(D)  = exp(-alpha * D - beta_X * D^2)
  ```

See the [Physics & MKM Model](https://cyricalphacell.readthedocs.io/en/latest/physics/) documentation for complete details.

---

## License

Distributed under the **GNU General Public License (GPL)**. See the `LICENSE` file for details.
