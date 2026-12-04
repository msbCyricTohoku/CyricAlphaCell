# Build & Run

## Prerequisites

* **CMake** >= 3.20
* **Fortran compiler** with OpenMP support (e.g., `gfortran` via GCC)
* **X11 development libraries** *(optional, required only for `cacplotter` SVG/X11 output)*:
  * Ubuntu / Debian: `sudo apt install gfortran cmake libx11-dev`
  * Fedora / RHEL: `sudo dnf install gcc-gfortran cmake libX11-devel`

## Compiling with CMake

### Standard Build (Auto-Detects X11)

```bash
cmake -S . -B build
cmake --build build -j
```

CMake compiles `cac.bin` with aggressive optimization flags (`-O3 -march=native -ffast-math -fno-math-errno -fno-trapping-math -funroll-loops`) and automatically enables Link-Time Optimization (IPO/LTO) if supported by your compiler.

If `libX11` is found, `cacplot.f90` is linked and `HAVE_X11` is defined. If X11 is not found, `cac.bin` still builds cleanly without plotting support.

### Headless / HPC Cluster Build (Disable X11)

To explicitly build without X11 dependencies on headless servers:

```bash
cmake -S . -B build -DENABLE_X11=OFF
cmake --build build -j
```

> **Note:** If `cac.bin` is built without X11 (`ENABLE_X11=OFF`), all `.dat` numerical output files are still generated normally, while SVG/X11 plotting is skipped with a warning.

## Running a Simulation

Pass your input script as the first command-line argument:

```bash
./build/cac.bin inputs.i
```

### Controlling CPU Threads (OpenMP)

By default, C.A.C uses all available CPU threads (`omp_get_max_threads()`) with dynamic scheduling (`schedule(dynamic, 1000)`). To specify a fixed thread count:

```bash
OMP_NUM_THREADS=16 ./build/cac.bin inputs.i
```

### Required Runtime Data Directory

Ensure the stopping power `.dedx` paths (and external SED table path, if `sed_db_file` is not set to `internal`) specified in your `.i` file exist relative to your working directory—for example:

```text
data/
├── water_liquid.dedx
├── muscle_skeletal.dedx
└── adipose_tissue.dedx
```