#--------------------------------------------------------------------------!
# NR build Makefile
#--------------------------------------------------------------------------!

NRROOT = ..
BINDIR = $(NRROOT)/bin
BUILDDIR = .

ifndef PHANTOM_DIR
    PHANTOM_DIR = ${shell if [ -d $$HOME/phantom ]; then echo $$HOME/phantom; fi}
endif

VPATH = $(NRROOT)/src/main $(NRROOT)/src/tests $(NRROOT)/src/generated \
        $(PHANTOM_DIR)/src/main $(PHANTOM_DIR)/src/tests $(PHANTOM_DIR)/src/utils

FC  = gfortran
CC  = gcc
FFLAGS = -O2 -std=f2008 -fall-intrinsics -Wall -Wno-unused-dummy-argument -g -cpp \
         -fdefault-real-8 -fdefault-double-8 \
         -I$(BUILDDIR) -J$(BUILDDIR)
CCFLAGS = -O2 -g -I$(NRROOT)/src/generated

# NR sources
SRCNR = kinds.f90 config.F90 add_dp.f90 add_dp_c.c test_bootstrap.f90 nrtest.f90

# Phantom sources (via VPATH; serial build — do not define -DMPI)
SRCPHANTOM = io.F90 mpi_utils.F90 utils_infiles.f90 utils_testsuite.f90

OBJNR = kinds.o config.o add_dp.o add_dp_c.o mesh_base.o boundary_conditions.o mesh_cartesian.o nr_options.o \
        fd_operators.o dissipation.o integrators.o scalar_wave.o \
        geom_layout.o geom_c.o metric_analytic.o geometry_kernels.o \
        spacetime_grid.o matter_source.o utils_matrix.o evolve_dummy.o evolve_bssn.o bssn_layout.o bssn_c.o evolve_bssn_rhs.o \
        z4c_layout.o z4c_c.o evolve_z4c_rhs.o evolve_z4c.o \
        ccz4_layout.o ccz4_c.o evolve_ccz4_rhs.o evolve_ccz4.o \
        ghg_layout.o ghg_c.o evolve_ghg_rhs.o evolve_ghg.o awa_analytic.o gauge_prescribed.o awa_initial_data.o nr_evolve.o \
        test_bootstrap.o test_mesh.o test_bc.o test_fd.o test_integrators.o test_wave.o test_geometry.o \
        test_evolve.o test_bssn.o test_z4c.o test_ccz4.o test_ghg.o test_awa.o test_bh.o test_flrw.o
OBJPHANTOM = io.o mpi_utils.o utils_infiles.o utils_testsuite.o
OBJS = $(OBJNR) $(OBJPHANTOM)

.PHONY: all test clean checkphantom codegen check-codegen test-sympy

all: checkphantom $(BINDIR)/nrtest

test: all test-sympy
	@echo
	@echo "Running NR unit tests..."
	@$(BINDIR)/nrtest
	@echo

test-sympy:
	@python3 $(NRROOT)/scripts/test_geometry_sympy.py
	@python3 $(NRROOT)/scripts/test_bssn_sympy.py
	@CC=$(CC) python3 $(NRROOT)/scripts/test_bssn_exact.py
	@python3 $(NRROOT)/scripts/test_z4c_sympy.py
	@python3 $(NRROOT)/scripts/test_ccz4_sympy.py
	@python3 $(NRROOT)/scripts/test_ghg_sympy.py

codegen:
	@python3 $(NRROOT)/scripts/emit_kernels.py
	@python3 $(NRROOT)/scripts/emit_bssn_rhs.py
	@python3 $(NRROOT)/scripts/emit_z4c_rhs.py
	@python3 $(NRROOT)/scripts/emit_ccz4_rhs.py
	@python3 $(NRROOT)/scripts/emit_ghg_rhs.py

check-codegen: codegen
	@git diff --exit-code $(NRROOT)/src/generated/

$(BINDIR)/nrtest: nrtest.o $(OBJS) | $(BINDIR)
	$(FC) $(FFLAGS) -o $@ nrtest.o $(OBJS)

nrtest.o: $(OBJS)
	$(FC) -c $(FFLAGS) $(NRROOT)/src/tests/nrtest.f90 -o $@

$(BINDIR):
	mkdir -p $(BINDIR)

# local config always from NR tree (not Phantom)
config.o: $(NRROOT)/src/main/config.F90
	$(FC) -c $(FFLAGS) $< -o $@

# Phantom F90 sources need -cpp for #ifdef MPI
io.o mpi_utils.o: %.o: %.F90
	$(FC) -c $(FFLAGS) $< -o $@

add_dp_c.o: add_dp_c.c
	$(CC) $(CCFLAGS) -c $< -o $@

evolve_bssn_rhs.o: evolve_bssn_rhs.c
	$(CC) $(CCFLAGS) -c $< -o $@

evolve_z4c_rhs.o: evolve_z4c_rhs.c
	$(CC) $(CCFLAGS) -c $< -o $@

evolve_ccz4_rhs.o: evolve_ccz4_rhs.c
	$(CC) $(CCFLAGS) -c $< -o $@

evolve_ghg_rhs.o: evolve_ghg_rhs.c
	$(CC) $(CCFLAGS) -c $< -o $@

geometry_kernels.o: geometry_kernels.c
	$(CC) $(CCFLAGS) -c $< -o $@

%.o: %.f90
	$(FC) -c $(FFLAGS) $< -o $@

checkphantom:
ifneq ("X$(PHANTOM_DIR)","X")
	@echo
	@echo "Compiling Phantom sources from $(PHANTOM_DIR)"
	@echo
else
	@echo
	@echo "ERROR: cannot find Phantom — set PHANTOM_DIR (e.g. export PHANTOM_DIR=$$HOME/phantom)"
	@echo
	@exit 1
endif

clean:
	rm -f $(BUILDDIR)/*.o $(BUILDDIR)/*.mod $(BINDIR)/nrtest
	rm -f $(NRROOT)/src/tests/test_bootstrap.in $(BUILDDIR)/test_bootstrap.in
	rm -f $(NRROOT)/src/tests/test_evolve.in $(BUILDDIR)/test_evolve.in

# module dependency order
kinds.o:
config.o: kinds.o
add_dp.o: kinds.o
mesh_base.o: kinds.o
boundary_conditions.o: kinds.o mesh_base.o
mesh_cartesian.o: kinds.o mesh_base.o boundary_conditions.o
nr_options.o: kinds.o utils_infiles.o
spacetime_grid.o: kinds.o
evolve_dummy.o: kinds.o mesh_base.o metric_analytic.o geom_c.o spacetime_grid.o
bssn_layout.o: kinds.o
bssn_c.o: kinds.o bssn_layout.o
evolve_bssn_rhs.o: $(NRROOT)/src/generated/evolve_bssn_rhs.c $(NRROOT)/src/generated/evolve_bssn_rhs.h
evolve_bssn.o: kinds.o mesh_base.o fd_operators.o dissipation.o bssn_layout.o bssn_c.o metric_analytic.o geom_c.o spacetime_grid.o nr_options.o boundary_conditions.o gauge_prescribed.o matter_source.o utils_matrix.o
z4c_layout.o: kinds.o
z4c_c.o: kinds.o z4c_layout.o
evolve_z4c_rhs.o: $(NRROOT)/src/generated/evolve_z4c_rhs.c $(NRROOT)/src/generated/evolve_z4c_rhs.h $(NRROOT)/src/generated/evolve_bssn_rhs.h
evolve_z4c.o: kinds.o mesh_base.o matter_source.o evolve_bssn.o fd_operators.o dissipation.o z4c_layout.o z4c_c.o metric_analytic.o geom_c.o spacetime_grid.o nr_options.o boundary_conditions.o gauge_prescribed.o
ccz4_layout.o: kinds.o
ccz4_c.o: kinds.o ccz4_layout.o
evolve_ccz4_rhs.o: $(NRROOT)/src/generated/evolve_ccz4_rhs.c $(NRROOT)/src/generated/evolve_ccz4_rhs.h $(NRROOT)/src/generated/evolve_bssn_rhs.h
evolve_ccz4.o: kinds.o mesh_base.o matter_source.o evolve_bssn.o fd_operators.o dissipation.o ccz4_layout.o ccz4_c.o metric_analytic.o geom_c.o spacetime_grid.o nr_options.o boundary_conditions.o gauge_prescribed.o
ghg_layout.o: kinds.o
ghg_c.o: kinds.o ghg_layout.o
evolve_ghg_rhs.o: $(NRROOT)/src/generated/evolve_ghg_rhs.c $(NRROOT)/src/generated/evolve_ghg_rhs.h
evolve_ghg.o: kinds.o mesh_base.o matter_source.o fd_operators.o dissipation.o ghg_layout.o ghg_c.o geom_c.o spacetime_grid.o nr_options.o boundary_conditions.o metric_analytic.o utils_matrix.o
awa_analytic.o: kinds.o
gauge_prescribed.o: kinds.o mesh_base.o nr_options.o awa_analytic.o
awa_initial_data.o: kinds.o mesh_base.o evolve_bssn.o evolve_z4c.o evolve_ccz4.o evolve_ghg.o bssn_layout.o z4c_layout.o ghg_layout.o awa_analytic.o
nr_evolve.o: kinds.o mesh_base.o nr_options.o spacetime_grid.o evolve_dummy.o evolve_bssn.o evolve_z4c.o evolve_ccz4.o evolve_ghg.o
matter_source.o: kinds.o
utils_matrix.o: kinds.o
fd_operators.o: kinds.o mesh_base.o nr_options.o
dissipation.o: kinds.o mesh_base.o nr_options.o
integrators.o: kinds.o mesh_base.o nr_options.o
scalar_wave.o: kinds.o mesh_base.o fd_operators.o dissipation.o integrators.o nr_options.o boundary_conditions.o
geom_layout.o: kinds.o
geom_c.o: kinds.o geom_layout.o
metric_analytic.o: kinds.o nr_options.o
geometry_kernels.o: $(NRROOT)/src/generated/geometry_kernels.c $(NRROOT)/src/generated/geometry_kernels.h
test_bootstrap.o: kinds.o add_dp.o io.o utils_infiles.o utils_testsuite.o
test_mesh.o: kinds.o mesh_base.o mesh_cartesian.o utils_testsuite.o
test_bc.o: kinds.o mesh_base.o mesh_cartesian.o boundary_conditions.o evolve_bssn.o bssn_layout.o scalar_wave.o nr_options.o utils_testsuite.o
test_fd.o: kinds.o mesh_base.o mesh_cartesian.o fd_operators.o dissipation.o utils_testsuite.o
test_integrators.o: kinds.o integrators.o utils_testsuite.o
test_wave.o: kinds.o mesh_base.o mesh_cartesian.o scalar_wave.o fd_operators.o boundary_conditions.o nr_options.o utils_testsuite.o
test_geometry.o: kinds.o geom_c.o geom_layout.o metric_analytic.o mesh_base.o mesh_cartesian.o \
	fd_operators.o nr_options.o utils_testsuite.o
test_evolve.o: kinds.o mesh_cartesian.o nr_evolve.o nr_options.o spacetime_grid.o io.o utils_infiles.o utils_testsuite.o
test_bssn.o: kinds.o metric_analytic.o mesh_cartesian.o nr_evolve.o evolve_bssn.o bssn_layout.o spacetime_grid.o boundary_conditions.o awa_initial_data.o nr_options.o utils_testsuite.o
test_z4c.o: kinds.o mesh_cartesian.o nr_evolve.o evolve_z4c.o z4c_layout.o awa_initial_data.o nr_options.o utils_testsuite.o
test_ccz4.o: kinds.o mesh_cartesian.o nr_evolve.o evolve_ccz4.o ccz4_layout.o awa_initial_data.o nr_options.o utils_testsuite.o
test_ghg.o: kinds.o mesh_cartesian.o nr_evolve.o evolve_ghg.o ghg_layout.o spacetime_grid.o nr_options.o utils_testsuite.o
test_awa.o: kinds.o mesh_cartesian.o nr_evolve.o awa_initial_data.o awa_analytic.o integrators.o nr_options.o utils_testsuite.o
test_bh.o: kinds.o mesh_cartesian.o nr_evolve.o evolve_bssn.o evolve_z4c.o evolve_ccz4.o evolve_ghg.o boundary_conditions.o integrators.o nr_options.o utils_testsuite.o
test_flrw.o: kinds.o mesh_base.o mesh_cartesian.o nr_evolve.o nr_options.o matter_source.o bssn_layout.o integrators.o utils_testsuite.o
nrtest.o: io.o mpi_utils.o test_bootstrap.o test_mesh.o test_bc.o test_fd.o test_integrators.o test_wave.o test_geometry.o test_evolve.o test_bssn.o test_z4c.o test_ccz4.o test_ghg.o test_awa.o test_bh.o test_flrw.o
io.o: config.o
mpi_utils.o: io.o
utils_infiles.o:
utils_testsuite.o: io.o mpi_utils.o