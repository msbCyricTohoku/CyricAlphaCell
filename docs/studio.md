# CyricAlphaCell Studio GUI

**CyricAlphaCell Studio** (`index.html`) is a browser-based 3D configurator for building, checking, running, and exporting C.A.C `.i` input scripts. You can open `index.html` directly in any modern browser to design and export `.i` files offline, or start it with the bundled Python launcher to run simulations directly from the interface.

## Key Features

* **Real-Time 3D Overlap Guard:** Automatically prevents overlapping cytoplasm spheres (`1.001x` minimum clearance) while dragging cells, editing coordinates, generating lattices, bulk-editing radii, or importing files.
* **2D and 3D Colony Generators:** Build non-overlapping `2D Hex Grid`, `2D Square Grid`, `2D Ring`, `1D Line (X)`, `3D HCP Spheroid`, or `3D Cubic Lattice` colonies (up to 500 cells) with custom spacing.
* **Bulk Cell Editing:** Select multiple cells with **Select All** (`Ctrl+A`) or `Ctrl+Click` / `Shift+Click` to update `R_nuc`, `R_cyto`, and `Source_Probability` across all selected cells at once while keeping their 3D positions unchanged. Leave any field blank to keep each cell's current value. Radii and 3D overlaps are validated before applying, and each bulk edit is stored as a single undo step. For distributed nuclear sources (`src_mode = 2`), one-click buttons let you assign equal weights to selected cells, normalize all weights to `1.0`, or zero out selected cells.
* **Run Directly from Studio:** Use the **Run CAC** button with the bundled local launcher (`cac_studio_launcher.py`) to run `cac.bin`, watch live terminal progress, and open the results folder when finished.
* **Drag-and-Drop Import:** Drop an existing `.i` script onto the viewport to inspect its 3D layout, edit parameters, and re-export.

## Running Simulations from Studio (Local Launcher)

A standard browser page cannot execute local binaries directly. To enable the **Run CAC** button, start the zero-dependency Python 3 launcher from your `CyricAlphaCell` root directory (no extra packages required):

```bash
python3 cac_studio_launcher.py
```

The launcher automatically finds `build/cac.bin`, resolves the `data/` directory, starts a local server on `http://127.0.0.1:8765`, and opens Studio in your browser. Click **Run CAC** in the top bar to write the input file, run the simulation, stream progress and errors into the Run window, and click **Open Results Folder** once the run completes.

Optional command-line flags:

```bash
python3 cac_studio_launcher.py --port 8765 --bin build/cac.bin --no-browser
```

* `--port`: Change the local HTTP port (default `8765`).
* `--bin`: Point to a custom `cac.bin` path if it is not in `build/cac.bin`.
* `--no-browser`: Start the server without opening a browser tab automatically.

For batch jobs, HPC clusters, or sharing configurations, the **Export .i File** button works with or without the launcher.

## Built-In Benchmark Cases

Load any benchmark from the **Load Example Case...** menu in the top bar. All three validation cases use the calibrated HSG reference cell parameter set from Sato et al. (2009): `d = 0.600 um`, `alpha_X = 0.192 Gy^-1`, `beta_X = 0.050 Gy^-2`, `y_0 = 108.0 keV/um`, and `y_D,X = 4.04 keV/um` (giving `alpha_0 = 0.0775 Gy^-1`).

| Benchmark | Geometry | Source and Mode | Medium | MKM Reference |
| :--- | :--- | :--- | :--- | :--- |
| **Starter** | 19-Cell 2D Hex Monolayer | 5.30 MeV, Mode 2 (Nuclei) | Liquid Water | HSG (Sato et al. 2009) |
| **Case 1 (TAT)** | 33-Cell 3D HCP Tumor Spheroid | Ac-225 (5.83 MeV), Mode 2 | Skeletal Muscle | HSG (Sato et al. 2009) |
| **Case 2 (Radon)** | 89-Cell 3D Bronchial Wall | Po-214 (7.69 MeV), Mode 1 (Point) | Liquid Water | HSG (Sato et al. 2009) |
| **Case 3 (Niche)** | 43-Cell 3D Adipocyte-Stem Niche | Po-210 (5.30 MeV), Mode 2 | Adipose Tissue | HSG (Sato et al. 2009) |

## Viewport Controls and Shortcuts

* **Drag Cell (2D views):** Move a cell in-plane with live 3D collision checking.
* **Ctrl+Click / Shift+Click:** Add or remove cells from a multi-cell selection for bulk editing.
* **Drag Golden Star (`src_mode = 1`):** Reposition the 3D point source in-plane.
* **Drag Empty Space:** Pan in 2D views, or orbit in the 3D view.
* **Mouse Wheel:** Zoom in and out.
* **Slice Slider:** Isolate interior Z, Y, or X planes in dense 3D colonies.

| Shortcut | Action |
| :--- | :--- |
| `1`, `2`, `3`, `4` | Switch between XY, XZ, YZ, and 3D Orbit views |
| `F` | Fit all cells and the point source into the viewport |
| `Ctrl+A` | Select all cells for bulk editing |
| `Ctrl+Z` / `Ctrl+Y` | Undo / Redo geometry edit |
| `Delete` / `Backspace` | Delete the selected cell(s) |