# NR — numerical relativity backend for GRSPH

Stage 0 skeleton: Fortran + C build, Phantom `testutils` / `infile_utils` via `PHANTOM_DIR`, and unit tests.

## Requirements

- `gfortran` and `gcc`
- A local Phantom checkout (default: `~/phantom`)

```bash
export PHANTOM_DIR=$HOME/phantom   # if not in ~/phantom
```

## Build and test

```bash
make          # builds bin/nrtest
make test     # build and run Stage 0 tests
make clean
```

## Layout

```
src/main/     NR Fortran and C (including minimal config.F90)
src/tests/    nrtest driver and test modules
build/        objects and modules
bin/          executables
```

Phantom sources (`utils_testsuite.f90`, `utils_infiles.f90`, `io.F90`, `mpi_utils.F90`) are compiled from `PHANTOM_DIR` via `VPATH`. Local `src/main/config.F90` supplies `module dim` with `mpi = .false.` only.

## Licence

NR code files are under the project licence. Linked Phantom sources remain under the Phantom licence — see Phantom `LICENSE`.
