# NR — numerical relativity backend for GRSPH

Stage 0 skeleton and Stage 1 Cartesian mesh abstraction, with Phantom `testutils` / `infile_utils` via `PHANTOM_DIR`.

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
make test     # build, run SymPy geometry checks, and run unit tests
make codegen  # regenerate src/generated/geometry_kernels.{c,h}
make clean
```

## Layout

```
src/main/     NR Fortran and C (mesh, FD, geometry bindings, …)
src/generated/ SymPy-generated geometry C kernels (do not edit by hand)
src/tests/    nrtest driver and test modules
scripts/      emit_kernels.py (codegen), test_geometry_sympy.py
build/        objects and modules
bin/          executables
```

Phantom sources (`utils_testsuite.f90`, `utils_infiles.f90`, `io.F90`, `mpi_utils.F90`) are compiled from `PHANTOM_DIR` via `VPATH`. Local `src/main/config.F90` supplies `module dim` with `mpi = .false.` only.

### Mesh (Stage 1)

- `mesh_base` — abstract type `mesh_type`; field storage `u(i,j,k,ivar)` with interior cells `i,j,k = 1..nx,ny,nz` and ghost layers `±nghost`
- `mesh_cartesian` — type `cartesian_mesh`; periodic and outgoing (Neumann stub) boundary conditions via `fill_ghosts`

### Geometry codegen (Stage 4)

SymPy generates inverse-metric, Christoffel, and Ricci C kernels in `src/generated/`. Fortran callers use `geom_c` (`iso_c_binding`) and `geom_layout` for flat-array indexing. Regenerate after editing `scripts/emit_kernels.py`:

```bash
pip install -r scripts/requirements.txt
make codegen
```

Unit tests in `test_geometry.f90` check Minkowski flatness and Schwarzschild vacuum (FD derivatives) via the generated kernels.

### Evolution dispatcher (Stage 5)

- `evolve` — runtime formulation dispatcher (`set_formulation`, `evolve_rhs`, `evolve_export_spacetime_grid`, …); callers never `use evolve_bssn` etc.
- `evolve_dummy` — stationary Minkowski stub backend
- `spacetime_grid` — tabulated metric arrays matching Phantom `metric_et_utils` shapes (`gcov`/`gcon`/`sqrtg`/`metricderivs` on `1..nx`)
- `options` — `write_options_evolve` / `read_options_evolve` via Phantom `infile_utils`

## Licence

NR code files are under the project licence. Linked Phantom sources remain under the Phantom licence — see Phantom `LICENSE`.
