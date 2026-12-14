# NR — numerical relativity backend for Phantom

An experimental code for evolving dynamical spacetimes, designed as a
backend library for the Phantom general relativistic smoothed particle
hydrodynamics code (https://github.com/danieljprice/phantom). It can also
be used as a standalone numerical relativity code, e.g. to evolve a
black-hole binary through merger. It contains an extensive suite of tests
on standard numerical relativity problems.

## Methods

- Formulations (`formulation` in the infile): chi-BSSN, Z4c (Hilditch et
  al. 2013), CCZ4 (Alic et al. 2012) and 3+1 generalized harmonic (GHG,
  Brown 2011). The pointwise right-hand sides and constraints are C kernels
  generated with SymPy from a single statement of the equations, and
  checked against exact solutions.
- Gauge: 1+log or harmonic-type slicing, frozen or prescribed lapse;
  integrated or moving-puncture Gamma-driver shift.
- Discretisation: vertex-centred Cartesian grid, centred finite
  differences of 2nd, 4th or 6th order with optional upwinded advection,
  Kreiss-Oliger dissipation and RK4 (or SSP-RK3) time integration.
- Mesh refinement: block-structured octree AMR with Berger-Oliger
  subcycling, refined about the punctures, in a wave-extraction zone, or by
  a curvature criterion; periodic or radiative (Sommerfeld) outer boundaries.
- Initial data: Bowen-York puncture data (Brandt & Bruegmann conformal
  factor, solved by Newton-Krylov on nested boxes), constraint-solved dust
  cosmologies, and analytic test spacetimes (gauge wave, Schwarzschild,
  FLRW, Gowdy).
- Diagnostics: Psi4 and its (2,2) mode, radiated energy and angular
  momentum, and ADM mass and angular momentum on extraction spheres;
  snapshots in Phantom's dump format (for splash) that also serve as
  restart files; metric slices for a host code.
- Coupling to Phantom: the host supplies the stress-energy tensor at each
  Runge-Kutta stage and reads back the 4-metric (`nr_api`).
- Experimental: `admtt`, a Hamiltonian scheme for point particles coupled
  to the transverse-traceless field, with the constraints solved on the
  mesh at every step and a generalised leapfrog integrator.

## Requirements

- `gfortran` and `gcc`
- Python 3 with SymPy (for codegen and the symbolic tests): `pip install -r scripts/requirements.txt`
- A local Phantom checkout (default: `~/phantom`) on the `phantom-nr` branch,
  which has `utils_dft.f90` (not yet in Phantom's main)

```bash
export PHANTOM_DIR=$HOME/phantom   # if not in ~/phantom
```

## Build and test

```bash
make                # builds bin/nrtest
make test           # SymPy and exact-solution kernel checks, then bin/nrtest
make bbh            # builds bin/nr, the black-hole binary driver
make codegen        # regenerate the SymPy-generated C kernels in src/generated/
make check-codegen  # check that src/generated/ is up to date with the scripts
make clean
```

OpenMP is on by default; pass `OPENMP=no` for a serial build. The default
optimisation targets the build machine (`-march=native`/`-mcpu=native`);
set `OPT=-O2` for a portable build.

The test suite needs no input files. `bin/nrtest` runs all the unit tests
(mesh, finite differences, boundaries, integrators, each formulation on
the AwA tests, black holes, FLRW, constraint solving, AMR and the elliptic
solver) and exits with a non-zero status if any fail. Subsets:

```bash
bin/nrtest elliptic   # elliptic solver only
make test-admtt       # the admtt scheme (slow: tens of minutes)
```

Overnight AwA gauge-wave robustness (default 1000 crossings): `scripts/run_awa_long.sh`. Comparison table: [`docs/awa_comparison.md`](docs/awa_comparison.md).

## Running a black-hole binary merger

```bash
make bbh
bin/nr bbh.in      # first run writes a default bbh.in and stops
# edit bbh.in, then
bin/nr bbh.in
```

Infiles use Phantom's `name = value ! comment` format. The run writes
`bbh.ev` (puncture tracks, constraint norms, Psi4 and radiated fluxes),
`bbh.adm` (ADM mass and angular momentum) and snapshots `bbh_00000`,
`bbh_00001`, .... After each snapshot `dumpfile` in the infile is set to
it, so running `bin/nr bbh.in` again continues the run.

Run options (with the values of an equal-mass merger from separation 10M,
finest spacing M/32 and a refined wave zone):

| option | value | meaning |
|---|---|---|
| `dumpfile` | `none` | snapshot to restart from (`none` = puncture initial data) |
| `mtot`, `q`, `sep` | `1`, `1`, `10` | total mass, mass ratio m2/m1 <= 1, coordinate separation |
| `ptan` | `0` | tangential momentum of each hole (0 = 2PN quasi-circular) |
| `nroot`, `dxroot` | `96`, `4` | root grid nodes per dimension and spacing |
| `tmax`, `dtdump` | `900`, `50` | end time and snapshot interval |
| `nrad`, `rext1..4` | `2`, `30`, `50` | number and radii of the extraction spheres |
| `tjunk` | `50` | start integrating Psi4 at t = r + tjunk |
| `dtslice` | `0` | interval of metric slices for a host code (0 = none) |

Evolution options (shared with the Phantom interface; see `nr_options`):

| option | value | meaning |
|---|---|---|
| `formulation` | `z4c` | `bssn`, `z4c`, `ccz4`, `ghg` (or `dummy`) |
| `fd_order` | `4` | finite-difference order (2, 4 or 6) |
| `courant` | `0.5` | Courant number |
| `eps_diss` | `0.2` | Kreiss-Oliger dissipation |
| `kappa1`, `kappa2` | `0.02`, `0` | constraint damping (Z4c/CCZ4/GHG) |
| `lapse_gauge` | `1pluslog` | `1pluslog`, `harmonic`, `frozen`, `prescribed` |
| `shift_gauge` | `puncture` | `puncture` (moving punctures) or `integrated` |
| `upwind_advection` | `T` | one-sided stencils for the advection terms |
| `chi_floor` | `1e-4` | floor on chi near the punctures |
| `enforce_algebraic` | `T` | reset det(gt) = 1 and tr(At) = 0 every stage |
| `outer_bc` | `radiative` | `radiative` for isolated systems, `periodic` otherwise |
| `amr_maxlevel` | `7` | number of refinement levels (finest dx = dxroot/2^7 = M/32 here) |
| `amr_blocksize` | `8` | nodes per block per dimension |
| `punc_radius` | `0.5` | radius of the finest level about each puncture (doubles per level) |
| `wave_radius`, `wave_level` | `60`, `1` | refined wave-extraction zone |
| `punc_id_nh` | `32` | resolution of the puncture initial-data boxes |

## Layout

```
src/main/     NR Fortran and C (mesh, FD, geometry bindings, …)
src/generated/ SymPy-generated geometry C kernels (do not edit by hand)
src/tests/    nrtest driver and test modules
scripts/      emit_kernels.py (codegen), test_geometry_sympy.py, run_awa_long.sh
docs/         AwA comparison table and notes
.github/      CI workflow (build against Phantom, run make test)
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

Copyright (c) 2026 Daniel Price and contributors.

NR is free software: you can redistribute it and/or modify it under the
terms of the GNU Lesser General Public License as published by the Free
Software Foundation, either version 2.1 of the License, or (at your option)
any later version. It is distributed in the hope that it will be useful, but
WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
FITNESS FOR A PARTICULAR PURPOSE. See [`LICENSE`](LICENSE) for the full text.

Each source file carries a short licence notice; the SymPy-generated
kernels in `src/generated/` are covered by the same licence. The Phantom
sources compiled in via `VPATH` remain under Phantom's own licence (GPLv3 or
later, see Phantom `LICENSE`), so executables linked against them, such as
`bin/nrtest`, are distributed under the GPL.
