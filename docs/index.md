![CyricAlphaCell Logo](img/logo.png)

*The banner above was generated directly with CyricAlphaCell: individual spherical cells are arranged to spell out the software name, with an alpha point source placed above the letters emitting radial particle tracks.*

# CyricAlphaCell (C.A.C) v1.0.1

**CyricAlphaCell (C.A.C)** is an open-source, OpenMP-accelerated Fortran Monte Carlo code for 3D cellular alpha-particle dosimetry, liquid-water microdosimetry, and radiobiological survival modeling.

* **Authors:** Mehrdad S. Beni and Hiroshi Watabe
* **Institution:** RARiS (formerly CYRIC) Nuclear Lab, Tohoku University, Sendai, Japan
* **License:** GNU General Public License (GPL)

## What C.A.C Does

* **3D Cellular Colony Transport:** Tracks alpha particles through arbitrary 3D layouts of spherical cells (cytoplasm and nucleus) using NIST ASTAR stopping power tables and optional Bohr energy-loss straggling.
* **Dual-Medium Scoring:** Evaluates particle slowing-down and cellular absorbed doses in the actual tissue medium (such as liquid water, skeletal muscle, or adipose tissue), while scoring dose-averaged LET (`LET_D,w`) and microdosimetry in unit-density liquid water (`1.0 g/cm^3`) for direct comparison with PHITS and Geant4-DNA.
* **Built-In Microdosimetry (`cac_sed`):** Computes a 60 x 200 liquid-water lineal-energy kernel `y*d(y|E)` at runtime using the Waligorski, Hamm, and Katz (WHK) radial dose model with site-restricted Bohr straggling (0.01 to 2.0 um), or reads an external `[T-SED]` lookup table.
* **Water y-Based MKM and Population Survival:** Derives the zero-LET intercept `alpha_0` from the user's reference photon beam (`y_D,X`), computes cell-specific `alpha_MKM` from each cell's `y*` spectrum, scales nuclear doses to a chosen colony mean dose, and outputs individual cell survival (`S_i`), population survival (`S_pop`), and iso-dose `RBE`.
* **Native Plotting (`cacplotter`):** Exports 9 vector `.svg` figures directly from Fortran with no Python or external plotting libraries needed, plus optional X11 preview windows.
* **Browser Configurator (`index.html`):** Lets you build 2D or 3D colonies with automatic 3D overlap checks, load built-in benchmark cases, and export ready-to-run `.i` input files.

## Quick Start

```bash
# 1. Build with CMake
cmake -S . -B build
cmake --build build -j

# 2. Run a simulation
OMP_NUM_THREADS=8 ./build/cac.bin inputs.i
```
