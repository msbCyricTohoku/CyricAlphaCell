# CyricAlphaCell Studio GUI

**CyricAlphaCell Studio** (`index.html`) is a zero-install, browser-based 3D configurator for building, validating, and exporting C.A.C v1.0.1 `.i` input scripts.

## Key Features

* **Real-Time 3D Overlap Guard:** Automatically blocks overlapping cytoplasm spheres (`1.001x` minimum clearance) during dragging, coordinate editing, lattice generation, and file import.
* **2D & 3D Colony Generators:** Generate strictly non-overlapping `2D Hex Grid`, `2D Square Grid`, `2D Ring`, `1D Line (X)`, `3D HCP Spheroid`, or `3D Cubic Lattice` colonies (up to 500 cells) with custom membrane clearance gaps.
* **Drag-and-Drop Import & Upgrade:** Drop any existing v1.0.0 or v1.0.1 `.i` file onto the viewport to inspect, modify, or automatically upgrade legacy v1.0.0 files to v1.0.1 format.
* **Interactive Cell Inspector:** Adjust 3D coordinates, `R_nuc`, `R_cyto`, and `Source_Probability` with live nearest-neighbor gap readouts and one-click probability normalization.

## Built-In Benchmark Cases

Select a case from the **Load Example Case...** menu in the top bar:

| Benchmark | Geometry | Source & Mode | Medium | MKM (`alpha_X`, `beta_X`) |
| :--- | :--- | :--- | :--- | :--- |
| **Starter** | 19-Cell 2D Hex Monolayer | 5.30 MeV · Mode 2 (Nuclei) | Liquid Water | 0.18, 0.02 |
| **Case 1 (TAT)** | 33-Cell 3D HCP Tumor Spheroid | Ac-225 (5.83 MeV) · Mode 2 | Skeletal Muscle | 0.15, 0.03 |
| **Case 2 (Radon)** | 89-Cell 3D Bronchial Wall | Po-214 (7.69 MeV) · Mode 1 (Point) | Liquid Water | 0.25, 0.025 |
| **Case 3 (Niche)** | 43-Cell 3D Adipocyte-Stem Niche | Po-210 (5.30 MeV) · Mode 2 | Adipose Tissue | 0.20, 0.02 |

## Viewport Controls & Shortcuts

* **Drag Cell (2D views):** Move cell in-plane with live 3D collision rejection.
* **Drag Golden Star (`src_mode = 1`):** Reposition the 3D point source in-plane.
* **Drag Empty Space:** Pan (2D views) or Orbit (3D view).
* **Mouse Wheel:** Zoom smoothly.
* **Slice Slider:** Isolate interior Z/Y/X planes of dense 3D colonies.

| Shortcut | Action |
| :--- | :--- |
| `1`, `2`, `3`, `4` | Switch between XY, XZ, YZ, and 3D Orbit views |
| `F` | Fit all cells and point source into the viewport |
| `Ctrl+Z` / `Ctrl+Y` | Undo / Redo geometry edit |
| `Delete` / `Backspace` | Delete currently selected cell |