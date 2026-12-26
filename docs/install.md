# Build and Run

## Prerequisites

* **CMake** 3.20 or newer
* **Fortran compiler** with OpenMP support (for example, `gfortran` from GCC)
* **X11 development libraries** *(optional, only needed for `cacplotter` SVG and X11 output)*:
  * Ubuntu / Debian: `sudo apt install gfortran cmake libx11-dev`
  * Fedora / RHEL: `sudo dnf install gcc-gfortran cmake libX11-devel`

## Compiling with CMake

### Standard Build (Auto-Detects X11)

```bash
cmake -S . -B build
cmake --build build -j
```

CMake builds `cac.bin` with `-O3 -march=native -ffast-math -fno-math-errno -fno-trapping-math -funroll-loops` and turns on Link-Time Optimization (LTO) if your compiler supports it.

When `libX11` is available, `cacplot.f90` is compiled in and `HAVE_X11` is defined. If X11 is missing, `cac.bin` still compiles normally without plotting.

### Headless / Server Build (Disable X11)

To build explicitly without X11 on a compute server or cluster:

```bash
cmake -S . -B build -DENABLE_X11=OFF
cmake --build build -j
```

> **Note:** When built with `ENABLE_X11=OFF`, all `.dat` numerical output files are written as usual, and SVG/X11 plotting is skipped with a short terminal message.

## Running a Simulation

Pass your input script as the first argument:

```bash
./build/cac.bin inputs.i
```

### Setting CPU Threads (OpenMP)

By default, C.A.C uses all available CPU threads (`omp_get_max_threads()`) with dynamic scheduling (`schedule(dynamic, 1000)`). To choose a specific thread count:

```bash
OMP_NUM_THREADS=16 ./build/cac.bin inputs.i
```

### Runtime Data Directory

Make sure the `.dedx` stopping power files (and any external SED table, if `sed_db_file` is not set to `internal`) exist at the paths listed in your `.i` file relative to where you run `cac.bin`. A typical layout looks like this:

```text
data/
├── water_liquid.dedx
├── muscle_skeletal.dedx
└── adipose_tissue.dedx
```