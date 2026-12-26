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

**Developers:** Mehrdad S. Beni & Hiroshi Watabe (RARiS Nuclear Lab, Tohoku University)  
**Docs:** https://cyricalphacell.readthedocs.io/en/latest/  
**Web Studio:** https://msbcyrictohoku.github.io/CyricAlphaCell/

## Overview

CyricAlphaCell (C.A.C) is an OpenMP-accelerated Fortran Monte Carlo code for 3D cellular alpha-particle dosimetry, liquid-water microdosimetry, and MKM radiobiology:

- **Dosimetry:** Nucleus/cytoplasm self-dose, cross-fire dose, and hit statistics using NIST ASTAR CSDA stopping powers with bounded Bohr straggling (7 bundled biological/tissue-equivalent media).
- **Microdosimetry (`cac_sed`):** Internal liquid-water `y*d(y)` spectra, `LET_D,w`, `y_D`, and saturation-corrected `y*` in unit-density water (`1.0 g/cm^3`).
- **Radiobiology (MKM):** Derives `alpha_0 = alpha_X - beta_X * z_1D,X` from reference photons and computes cell-specific `S_i(D_i, alpha_i)`, population survival `S_pop`, and iso-dose `RBE` (default: Sato et al. 2009 HSG parameters: `d = 0.6 um`, `y_0 = 108 keV/um`, `y_D,X = 4.04 keV/um`, `alpha_X = 0.192 Gy^-1`, `beta_X = 0.050 Gy^-2`).
- **Tools:** Native vector `.svg` plotting (`cacplotter`) and browser-based colony design/execution via C.A.C Studio.

## Quick Start

Requires `gfortran` (OpenMP), `cmake >= 3.20`, and `make` (pass `-DENABLE_X11=OFF` on headless systems).

```bash
git clone https://github.com/msbcyrictohoku/CyricAlphaCell.git
cd CyricAlphaCell
cmake -S . -B build
cmake --build build -j
OMP_NUM_THREADS=8 ./build/cac.bin inputs.i
```

See the [full documentation](https://cyricalphacell.readthedocs.io/en/latest/) for input schemas, physics details, outputs, and benchmarks.

## License

GNU General Public License v3.0 (GPLv3). See `LICENSE`.
