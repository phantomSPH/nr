# NR — numerical relativity backend for the Phantom SPH code

This is an experimental code designed for evolving dynamical spacetimes
as a backend library for the Phantom general relativistic smoothed
particle hydrodynamics code (https://github.com/danieljprice/phantom).
Can also be used as a standalone numerical relativity code. Supports
various standard numerical relativity solvers (BSSN, ZZC4, GHG) as 
well as some more experimental ideas (admtt).

Contains an extensive benchmark suite on standard nr test problems.

## Requirements

- `gfortran` and `gcc`
- Python 3 with SymPy (for geometry codegen and symbolic tests): `pip install -r scripts/requirements.txt`
- A local Phantom checkout (default: `~/phantom`)

```bash
export PHANTOM_DIR=$HOME/phantom   # if not in ~/phantom
```

## Build and test

```bash
make          # builds bin/nrtest
make test     # build, run SymPy and exact-solution kernel checks, and run unit tests
make codegen  # regenerate the SymPy-generated C kernels in src/generated/
make clean
```

Overnight AwA gauge-wave robustness (default 1000 crossings): `scripts/run_awa_long.sh`. Comparison table: [`docs/awa_comparison.md`](docs/awa_comparison.md).

## Layout

```
src/main/     NR Fortran and C (mesh, FD, geometry bindings, …)
src/generated/ SymPy-generated geometry C kernels (do not edit by hand)
src/tests/    nrtest driver and test modules
scripts/      emit_kernels.py (codegen), test_geometry_sympy.py, run_awa_long.sh
docs/         AwA comparison table and notes
build/        objects and modules
bin/          executables
```

Phantom sources (`utils_testsuite.f90`, `utils_infiles.f90`, `io.F90`, `mpi_utils.F90`) are compiled from `PHANTOM_DIR` via `VPATH`. Local `src/main/config.F90` supplies `module dim` with `mpi = .false.` only.

### Mesh

- `mesh_base` — abstract type `mesh_type`; field storage `u(i,j,k,ivar)` with interior cells `i,j,k = 1..nx,ny,nz` and ghost layers `±nghost`
- `mesh_cartesian` — type `cartesian_mesh`; periodic (`bc_periodic`), zero-gradient (`bc_outgoing`), and Sommerfeld (`bc_sommerfeld`) faces via `fill_ghosts` and `boundary_conditions`
- `boundary_conditions` — prescribed analytic profiles and first-order Sommerfeld extrapolation for scalar waves on outer faces

### Finite differences and scalar wave

- `fd_operators` — centred 2nd- and 4th-order first and second derivatives; order from `options%fd_order` (default 4)
- `dissipation` — Kreiss-Oliger operator (4th spatial derivative stencil)
- `scalar_wave` — second-order wave equation; Laplacian and gradient use `fd_operators` at a single `fd_order` throughout

### Geometry codegen

SymPy generates inverse-metric, Christoffel, and Ricci C kernels in `src/generated/`. Fortran callers use `geom_c` (`iso_c_binding`) and `geom_layout` for flat-array indexing. Regenerate after editing `scripts/emit_kernels.py`:

```bash
pip install -r scripts/requirements.txt
make codegen
```

Unit tests in `test_geometry.f90` check Minkowski flatness and Schwarzschild vacuum (FD derivatives) via the generated kernels. Metric FD stencils in `metric_analytic` match `fd_operators` at the same order (2 or 4); cross-derivatives use sequential same-order differencing.

### Evolution dispatcher

- `nr_evolve` — runtime formulation dispatcher (`set_formulation`, `evolve_rhs`, `evolve_export_spacetime_grid`, …); callers never `use evolve_conformal` etc.
- `evolve_dummy` — stationary Minkowski stub backend
- `evolve_conformal` — the conformal formulations chi-BSSN, Z4c (Hilditch et al. 2013) and CCZ4 (Alic et al. 2012), sharing variables (`conformal_layout`) and discretisation, with 1+log or harmonic-type (`harmonic_f`) slicing and a Gamma-driver shift. Their RHS and constraint kernels (`src/generated/evolve_{bssn,z4c,ccz4}_rhs.c`) are generated from one SymPy statement of the equations (`scripts/conformal_rhs.py`) and checked against exact solutions by `scripts/test_conformal_exact.py`: Schwarzschild and FLRW dust in time-dependent coordinates and, for CCZ4, any metric with a non-zero Z field via the effective source of the damped Z4 equations
- `matter_source` — the covariant T_munu on the grid (e.g. deposited by Phantom), converted to rho, S_i, S_ij for the evolution
- `spacetime_grid` — tabulated metric arrays matching Phantom `metric_et_utils` shapes (`gcov`/`gcon`/`sqrtg`/`metricderivs` on `1..nx`)
- `nr_options` — `write_options_evolve` / `read_options_evolve` via Phantom `infile_utils`

## Licence

NR code files are under the project licence. Linked Phantom sources remain under the Phantom licence — see Phantom `LICENSE`.
