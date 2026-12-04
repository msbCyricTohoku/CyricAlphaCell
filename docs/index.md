# CyricAlphaCell (C.A.C) v1.0.1

**CyricAlphaCell (C.A.C)** is an open-source, OpenMP-accelerated Fortran Monte Carlo framework for 3D cellular alpha-particle dosimetry, liquid-water microdosimetry, and radiobiological survival modeling.

* **Authors:** Mehrdad S. Beni and Hiroshi Watabe
* **Institution:** RARiS (formerly CYRIC) Nuclear Lab, Tohoku University, Sendai, Japan
* **License:** GNU General Public License (GPL)

## Core Capabilities

* **3D Cellular Colony Transport:** Tracks primary alpha particles through arbitrary 3D arrangements of spherical cells (cytoplasm + nucleus) using CSDA stopping power tables and optional Bohr energy-loss straggling.
* **Dual-Medium Consistency:** Evaluates alpha slowing-down and cellular absorbed dose in the actual tissue medium (liquid water, skeletal muscle/tumor, or adipose tissue), while scoring dose-averaged LET (`LET_D,w`) and microdosimetry strictly in unit-density liquid water (`1.0 g/cm^3`) for direct comparison with PHITS and Geant4-DNA.
* **Built-In Microdosimetry Engine (`cac_sed`):** Computes a 60 × 200 liquid-water lineal-energy kernel `y*d(y|E)` on the fly using the Waligorski–Hamm–Katz (WHK) radial dose profile and site-restricted Bohr straggling (0.01–2.0 µm), or loads an external `[T-SED]` lookup table.
* **True y-Based MKM Radiobiology:** Calculates single-event specific energy (`z_F`), domain dose-mean specific energy (`z_1D`), dose-mean lineal energy (`y_D`), saturation-corrected lineal energy (`y*`), surviving fraction `S(D)`, and Relative Biological Effectiveness (`RBE`) per cell.
* **Native Plotting (`cacplotter`):** Generates 19 publication-ready vector `.svg` figures directly from Fortran—no Python or external plotting dependencies required—plus optional interactive X11 windows.
* **Browser-Based Configurator (`index.html`):** Design 2D/3D colonies with a real-time 3D overlap guard, load benchmark cases, and export ready-to-run `.i` scripts.

## Quick Start

```bash
# 1. Build with CMake
cmake -S . -B build
cmake --build build -j

# 2. Run a simulation
OMP_NUM_THREADS=8 ./build/cac.bin inputs.i
```