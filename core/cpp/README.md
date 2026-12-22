# PB3D core in C++20

A modern C++20 translation of the original Fortran 77 solver in
`../fortran/PB3D.CORE.for`, using Eigen for linear algebra.

The program reads the same `.IN` files and writes the same `PB3D-*.OUT`
files (including the Fortran edit-descriptor layout), so existing input
decks and post-processing scripts keep working.

## Build

The solver is a sub-project of the top-level CMake project, so configure it
from the repository root:

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --target pb3d-cpp -j
```

The executable is written to `build/core/cpp/pb3d-solver-cpp`, mirroring the
source tree; the Fortran core writes `build/core/fortran/pb3d-solver-fortran`.
Add `-DPB3D_STATIC=ON` to link statically, and `-DPB3D_BUILD_FORTRAN=OFF` to
skip the Fortran core.

OpenMP is enabled by default when the compiler supports it and can be turned
off with `-DPB3D_OPENMP=OFF`.  Without a usable OpenMP runtime (including when
`-DPB3D_STATIC=ON` cannot find a static one) the core builds and runs
serially.  The number of threads is controlled by `OMP_NUM_THREADS` or the
usual OpenMP runtime settings; independent members and shear walls are solved
in parallel while assembly and output remain deterministic.

Eigen comes from the `core/cpp/extern/eigen` submodule
(`git submodule update --init`); a system Eigen installation is used as a
fallback when the submodule is absent, and `-DPB3D_EIGEN_DIR=<dir>` points at
another copy.

Run the solver from a directory containing the input deck and any
accelerogram files:

```sh
cd some-run-directory
/path/to/build/core/cpp/pb3d-solver-cpp NEW.BOXHOUSE.IN
```

## Layout

| file | contents |
| --- | --- |
| `src/model.hpp` | input parser and model/element data structures |
| `src/shape.hpp` | frame and pseudo-nail shape functions, constitutive laws |
| `src/linalg.hpp` | Eigen aliases and computed Gauss–Legendre quadrature |
| `src/wall.cpp` | pseudo-nail wall sub-problem (original `SHYSTW`) |
| `src/analysis.cpp` | assembly, Newmark stepping, static driver, output |
| `src/format.hpp` | Fortran `E`/`F`/`I` and list-directed formatting |
| `src/main.cpp` | command-line entry point |

Compared with the 3,345-line fixed-form Fortran source, the C++ version
is about 1,970 lines and replaces the hand-written packed/band matrix and
Cholesky code with Eigen.  The 193-line `GAUSS` lookup table is replaced
by a short Newton iteration for Gauss–Legendre nodes and weights.

The global system uses dense Eigen Cholesky for small models and an
Eigen sparse Cholesky for larger ones.  The 63-dof wall sub-problem stays
dense in both cases.

## Verification

All four example decks were run against the Fortran reference built with
`-ffixed-line-length-none`.  For `BOXHOUSE`, `HOUSE1` and `HOUSE2` the five
`PB3D-*.OUT` files have the same line count and layout as the reference;
for `UBC3S` the Fortran run was stopped after 590 s, so the comparison covers
the common prefix.  The remaining differences are in the numbers.

| deck | steps | C++ | Fortran | agreement |
| --- | --- | --- | --- | --- |
| `NEW.BOXHOUSE.IN` | 2504 | 2.4 s | 4.9 s | same line counts; first last-digit difference at step 79 (DSP), values remain close through step ~240 |
| `NEW.HOUSE1.IN` | 998 | 151 s | 142 s | same line counts; early steps match to the printed digits, first CHECK difference at step 25 |
| `NEW.HOUSE2.IN` | 998 | 163 s | 146 s | same line counts; first last-digit differences at step 14 (drift) and step 20 (CHECK) |
| `NEW.UBC3S.IN` | 2504 | 316 s | 316 steps in 590 s (timed out) | same layout over common steps; first last-digit CHECK difference at step 4 |

For the long records, fewer steps than the record length are reported as
fully converged, because the reference accepts the state and moves on to
the next step once the iteration converges at a halved time step instead
of retrying the remainder of the step; both codes behave this way, and
the response histories still get one record per step in both.

Once the response becomes nonlinear the two codes drift apart: the
tolerance checks in the Newton loop are knife-edge comparisons, so a
last-digit difference changes the iteration count and after a few hundred
steps the trajectories are unrelated.  A Fortran build with `-ffast-math`
shows the same behaviour against the `-O2` build, including the same first
differing output line for `HOUSE2`, so this is a property of the model and
not of the translation.  Initial wall stiffnesses, the fundamental
frequency and the first steps agree to the printed precision.

## Reference-build notes

- The Fortran source has a line longer than 72 columns around the wall
  tangent stiffness (`...*FAC1*FAC2`).  A default `gfortran` fixed-form
  build truncates it and breaks the wall solver.  Compile the reference
  with `-ffixed-line-length-none` when comparing results.
- The Fortran `OUT` routine declares `UZ` but never assigns it, so
  `PB3D-PLOT.OUT` always contains zero for the third displacement
  component.  The C++ writer reproduces that layout for regression
  compatibility.
- Nonlinear dynamic runs are sensitive to floating-point operation
  order once the response becomes large: a reference Fortran build with
  `-ffast-math` diverges from the ordinary `-O2` build in the same way
  as the C++ version does.  Early steps and initial stiffness values
  agree to the printed precision.
- The static branches need a load/displacement history file, but the
  reference opens `FRCFILE`/`DSPFILE`, two character variables it never
  assigns, so a static case cannot be run with the original binary.  The
  C++ version reads the history file from its second command-line
  argument instead, so the static path is implemented but has no Fortran
  output to compare against.
