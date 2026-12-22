# PB3D

**This application is licensed under GNU GPLv3 except for the logo of the University of Canterbury (`UC.ico` and `UCBLACK.svg`).**

[![Build status](https://github.com/TLCFEM/PB3D/actions/workflows/build.yml/badge.svg)](https://github.com/TLCFEM/PB3D/actions/workflows/build.yml)

---

## How To Use

The `PB3D` is a preprocessor to prepare input file for analysis of timber structures. As in many programs, the three axes are presented by RGB colors. That is, red line represents $$x$$-axis, green line represents $$y$$-axis and blue line represents $$z$$-axis. The creation of model follows a quite straightforward flow:

1. define node or node grids,
2. define materials and sections for frame and wall elements,
3. define elements,
4. define boundary conditions and point masses,
5. configure analysis settings.

Users can use the tabs from left to right to accomplish those tasks.

### Node

Users can either create single nodes or rectangular grid of nodes under the `Node` tab. The tag/label is automatically managed so often users do not need to assign tags manually. The `Incre` column defines the spacing of grid lines in each direction while the `Repeat` column defines the number of grid lines in each direction.

The following operations are implemented to modify nodes.

#### Remove A Single Node

1. Select node tag from the list, the selected node will be highlighted.
2. Click `Apply`.

#### Remove Nodes With Fixed Interval

1. Assign the start, interval and end tags. The selected nodes will be highlighted.
    1. If start tag is left empty, only end node will be selected.
    2. If end tag is left empty, only start node will be selected.
    3. If interval is left empty, only start and end nodes will be selected.
2. Click `Apply`.

#### Remove Nodes On Given Plane/Line

1. Assign parameters $$a$$, $$b$$ and $$c$$ values. All nodes which satisfy $$x=a$$, $$y=b$$ and $$z=c$$ will be highlighted. Leave any empty if not wanted.
2. Click `Apply`.

#### Change Coordinates

1. Assign new coordinates $$x$$, $$y$$ and $$z$$.
2. Click `Apply`.

### Section

For each section type, fill in all required parameters and click `Add` to add sections. Tags will be automatically increased but users can also assign tags manually. To remove sections, select sections from the list and click `Remove`. The section information will be printed for reference.

### Element

To add elements, users shall perform the following steps.

1. Select element type from the list, select orientation if necessary.
2. Select section from the list, which will be automatically updated depending on the element type. The section information will be printed for reference.
3. Select two nodes from the list.
4. To add multiple elements which follow a rectangular pattern, assign increment of two nodes along three axes and define how many elements should be added along each direction via `Repeat` column.

It is possible to split an element to a number of elements, to do so, select target element from the list, enter how many elements to split and click `Split`.

### BC & Load

A similar logic is used to define boundary conditions and loads/masses.

1. Select a start node from the list.
2. Define the increment of tag along each axis via `Incre X`, `Incre Y` and `Incre Z` and the number of nodes via `Repeat I`, `Repeat J` and `Repeat K`.
3. Go to `BC` or `Load/Mass` and assign desired conditions/values and click `Add`.

### Run Analysis

To perform the analysis, select the executable via `Select EXE`, save the model and click `Run`. If an analysis executable (`pb3d-solver-fortran` or `pb3d-solver-cpp`, with `.exe` on Windows) is placed under the folder that contains the GUI application, there is no need to explicitly `Select EXE`, one can directly click `Run`. The `Solver Status` panel below the `Run` controls shows whether the solver is running, how long it has been running, and whether it has finished with the result files ready.

Whenever the model is changed, please remember to save the model to the new file.

### Build The Analysis Cores

The repository is configured with CMake.  The original Fortran analysis core
(`core/fortran/`) and the C++20 translation (`core/cpp/`) are two sub-projects
of one top-level project; Eigen is vendored as the `core/cpp/extern/eigen`
submodule, which tracks upstream `master`.

Clone the repository with its submodule, or fetch it in an existing checkout:

```bash
git clone --recurse-submodules <url>
# or
git submodule update --init
```

Configure and build both cores:

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
```

This produces `build/core/fortran/pb3d-solver-fortran` (Fortran) and
`build/core/cpp/pb3d-solver-cpp` (C++), each in the subdirectory matching its
sources.  Useful options:

| option | effect |
| --- | --- |
| `-DPB3D_BUILD_FORTRAN=OFF` | skip the Fortran core |
| `-DPB3D_BUILD_CPP=OFF` | skip the C++ core |
| `-DPB3D_STATIC=ON` | link statically, so no compiler runtime libraries are needed on the target machine |
| `-DPB3D_OPENMP=OFF` | disable OpenMP and build the C++ core serially |
| `-DPB3D_EIGEN_DIR=<dir>` | use another Eigen tree instead of `core/cpp/extern/eigen` |

The C++ core uses OpenMP by default when the compiler provides it; if OpenMP
is unavailable, or a static runtime cannot be linked with
`-DPB3D_STATIC=ON`, it falls back to a serial build.  At run time the thread
count follows the usual `OMP_NUM_THREADS` environment variable.

`ctest --test-dir build` runs both cores on `example/NEW.BOXHOUSE.IN` as a
smoke test.

The CMake files are formatted with `cmakefmt`, configured by `.cmakefmt.yaml`:

```bash
cmakefmt --in-place CMakeLists.txt core/fortran core/cpp/CMakeLists.txt
```

The Fortran target adds `-ffixed-line-length-none`.  The source needs it: the
wall tangent stiffness is written past column 72, and a default fixed-form
build would silently drop the tail of that statement and zero the wall bending
stiffness.  The CMake build also compiles it with `-O2` in `Release`, which is
what the reference outputs in `core/cpp/README.md` were compared against.

### Rendering Settings

It is possible to customize the rendering of model via all functionalities provided under `Settings` tab. The `View` group toggles the visibility of the axis, grid, boundary conditions, loads, and each element type, and resets the camera or the whole model. Colour, size, and view sliders adjust the appearance of the rendered model. The `Interface` group provides a `UI Scale` control (50% to 300%) that enlarges interface text, controls, and viewport labels for high-DPI displays; the chosen scale is saved and restored on the next start.

