#--------------------------------------------------------------------------!
# NR build Makefile
#--------------------------------------------------------------------------!

NRROOT = ..
BINDIR = $(NRROOT)/bin
BUILDDIR = .

ifndef PHANTOM_DIR
    PHANTOM_DIR = ${shell if [ -d $$HOME/phantom ]; then echo $$HOME/phantom; fi}
endif

VPATH = $(NRROOT)/src/main $(NRROOT)/src/tests $(NRROOT)/src/generated $(NRROOT)/src/utils \
        $(PHANTOM_DIR)/src/main $(PHANTOM_DIR)/src/tests $(PHANTOM_DIR)/src/utils

FC  = gfortran
CC  = gcc
# optimisation: tuned to the build machine (OPT can be overridden, e.g.
# OPT=-O2 for a portable build)
ifeq ($(shell uname -m), arm64)
    OPT ?= -O3 -funroll-loops -mcpu=native
else
    OPT ?= -O3 -funroll-loops -march=native
endif
FFLAGS = $(OPT) -std=f2008 -fall-intrinsics -Wall -Wno-unused-dummy-argument -g -cpp \
         -fdefault-real-8 -fdefault-double-8 \
         -I$(BUILDDIR) -J$(BUILDDIR)
CCFLAGS = $(OPT) -g -I$(NRROOT)/src/generated

# OpenMP parallel loops over the grid (OPENMP=no for a serial build)
OPENMP ?= yes
ifeq ($(OPENMP), yes)
    FFLAGS += -fopenmp
endif

# NR sources
SRCNR = kinds.f90 config.F90 add_dp.f90 add_dp_c.c test_bootstrap.f90 nrtest.f90

# Phantom sources (via VPATH; serial build — do not define -DMPI)
SRCPHANTOM = io.F90 mpi_utils.F90 utils_infiles.f90 utils_testsuite.f90 utils_dft.f90 utils_dumpfiles.f90

OBJNR = kinds.o config.o add_dp.o add_dp_c.o mesh_base.o boundary_conditions.o boundary_radiative.o mesh_cartesian.o nr_options.o \
        fd_operators.o dissipation.o integrators.o scalar_wave.o \
        geom_layout.o geom_c.o metric_analytic.o geometry_kernels.o \
        spacetime_grid.o utils_matrix.o matter_source.o evolve_dummy.o conformal_layout.o conformal_c.o evolve_bssn_rhs.o \
        evolve_z4c_rhs.o evolve_ccz4_rhs.o evolve_conformal.o \
        ghg_layout.o ghg_c.o evolve_ghg_rhs.o evolve_ghg.o awa_analytic.o gauge_prescribed.o awa_initial_data.o nr_evolve.o \
        utils_dft.o constraint_solver.o amr_hierarchy.o amr_tagging.o amr_dump.o elliptic_amr.o puncture_data.o gw_extract.o slice_io.o nr_api.o \
        mesh_fd.o tt_projection.o particle_mesh.o tt_field.o krylov.o admtt_kernel.o admtt_c.o trumpet_profile.o \
        puncture_fields.o hamiltonian_admtt.o step_admtt.o \
        test_bootstrap.o test_mesh.o test_bc.o test_fd.o test_integrators.o test_wave.o test_geometry.o \
        test_evolve.o test_bssn.o test_z4.o test_ghg.o test_awa.o test_bh.o test_flrw.o test_constraints.o \
        test_amr.o test_elliptic.o test_ttfield.o test_admtt.o
OBJPHANTOM = io.o mpi_utils.o utils_infiles.o utils_testsuite.o utils_dumpfiles.o
OBJS = $(OBJNR) $(OBJPHANTOM)

# library for a host code: everything except the tests, the minimal dim
# module (config.o) and the Phantom utilities (including utils_dft, used by
# the constraint solver), which the host provides
LIBDIR = $(NRROOT)/lib
OBJLIB = $(filter-out config.o add_dp.o add_dp_c.o utils_dft.o test_%.o,$(OBJNR))

.PHONY: all lib test test-admtt clean checkphantom codegen check-codegen test-sympy nr bbh

all: checkphantom $(BINDIR)/nrtest

test: all test-sympy
	@echo
	@echo "Running NR unit tests..."
	@$(BINDIR)/nrtest
	@echo

# reduced Hamiltonian in the ADM-TT gauge (slow: tens of minutes)
test-admtt: all
	@$(BINDIR)/nrtest admtt

test-sympy:
	@python3 $(NRROOT)/scripts/test_admtt_kernel.py
	@python3 $(NRROOT)/scripts/test_geometry_sympy.py
	@python3 $(NRROOT)/scripts/test_bssn_sympy.py
	@CC=$(CC) python3 $(NRROOT)/scripts/test_conformal_exact.py
	@CC=$(CC) python3 $(NRROOT)/scripts/test_ghg_exact.py

codegen:
	@python3 $(NRROOT)/scripts/emit_kernels.py
	@python3 $(NRROOT)/scripts/emit_bssn_rhs.py
	@python3 $(NRROOT)/scripts/emit_z4c_rhs.py
	@python3 $(NRROOT)/scripts/emit_ccz4_rhs.py
	@python3 $(NRROOT)/scripts/emit_ghg_rhs.py
	@python3 $(NRROOT)/scripts/emit_admtt_kernel.py
	@python3 $(NRROOT)/scripts/emit_trumpet.py

check-codegen: codegen
	@git diff --exit-code $(NRROOT)/src/generated/

$(BINDIR)/nrtest: nrtest.o $(OBJS) | $(BINDIR)
	$(FC) $(FFLAGS) -o $@ nrtest.o $(OBJS)

# evolution of a black-hole binary in vacuum
nr bbh: checkphantom $(BINDIR)/nr

$(BINDIR)/nr: nr.o $(OBJS) | $(BINDIR)
	$(FC) $(FFLAGS) -o $@ nr.o $(OBJS)

nr.o: $(OBJS)

nrtest.o: $(OBJS)
	$(FC) -c $(FFLAGS) $(NRROOT)/src/tests/nrtest.f90 -o $@

$(BINDIR):
	mkdir -p $(BINDIR)

# libnr.a and the module file of its public interface, nr_api
lib: checkphantom $(OBJS)
	mkdir -p $(LIBDIR)
	rm -f $(LIBDIR)/libnr.a
	ar rcs $(LIBDIR)/libnr.a $(OBJLIB)
	cp nr_api.mod slice_io.mod $(LIBDIR)/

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

# long straight-line code, so optimise lightly
admtt_kernel.o: admtt_kernel.c admtt_kernel.h
	$(CC) -c -O1 $< -o $@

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
	rm -f $(BUILDDIR)/*.o $(BUILDDIR)/*.mod $(BINDIR)/nrtest $(BINDIR)/nr
	rm -f $(LIBDIR)/libnr.a $(LIBDIR)/nr_api.mod $(LIBDIR)/slice_io.mod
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
evolve_bssn_rhs.o: $(NRROOT)/src/generated/evolve_bssn_rhs.c $(NRROOT)/src/generated/evolve_bssn_rhs.h
evolve_z4c_rhs.o: $(NRROOT)/src/generated/evolve_z4c_rhs.c $(NRROOT)/src/generated/evolve_z4c_rhs.h
evolve_ccz4_rhs.o: $(NRROOT)/src/generated/evolve_ccz4_rhs.c $(NRROOT)/src/generated/evolve_ccz4_rhs.h
ghg_layout.o:
ghg_c.o:
evolve_ghg_rhs.o: $(NRROOT)/src/generated/evolve_ghg_rhs.c $(NRROOT)/src/generated/evolve_ghg_rhs.h
evolve_ghg.o: kinds.o mesh_base.o matter_source.o fd_operators.o dissipation.o ghg_layout.o ghg_c.o geom_c.o spacetime_grid.o nr_options.o boundary_conditions.o metric_analytic.o gauge_prescribed.o utils_matrix.o
awa_analytic.o: kinds.o
gauge_prescribed.o: kinds.o mesh_base.o nr_options.o awa_analytic.o
awa_initial_data.o: kinds.o mesh_base.o evolve_conformal.o evolve_ghg.o conformal_layout.o ghg_layout.o awa_analytic.o
nr_evolve.o: kinds.o mesh_base.o nr_options.o spacetime_grid.o evolve_dummy.o evolve_conformal.o evolve_ghg.o ghg_layout.o conformal_layout.o
matter_source.o: kinds.o utils_matrix.o
nr_api.o: kinds.o mesh_base.o mesh_cartesian.o amr_hierarchy.o amr_tagging.o nr_evolve.o nr_options.o \
          conformal_layout.o matter_source.o spacetime_grid.o utils_infiles.o constraint_solver.o \
          amr_dump.o utils_dumpfiles.o
amr_hierarchy.o: kinds.o mesh_base.o mesh_cartesian.o matter_source.o
amr_tagging.o: kinds.o amr_hierarchy.o
amr_dump.o: kinds.o amr_hierarchy.o utils_dumpfiles.o
elliptic_amr.o: kinds.o amr_hierarchy.o
mesh_fd.o: kinds.o fd_operators.o
tt_projection.o: kinds.o mesh_fd.o utils_dft.o
particle_mesh.o: kinds.o mesh_fd.o
tt_field.o: kinds.o mesh_fd.o tt_projection.o
krylov.o: kinds.o
trumpet_profile.o: kinds.o
puncture_fields.o: kinds.o tt_projection.o trumpet_profile.o
admtt_c.o:
hamiltonian_admtt.o: kinds.o mesh_fd.o tt_projection.o particle_mesh.o krylov.o admtt_c.o puncture_fields.o \
                     mesh_base.o amr_hierarchy.o elliptic_amr.o
step_admtt.o: kinds.o mesh_fd.o hamiltonian_admtt.o
test_ttfield.o: kinds.o mesh_fd.o tt_projection.o particle_mesh.o tt_field.o utils_testsuite.o
test_admtt.o: kinds.o mesh_fd.o tt_projection.o tt_field.o admtt_c.o hamiltonian_admtt.o step_admtt.o puncture_fields.o \
              test_ttfield.o utils_testsuite.o
test_elliptic.o: kinds.o mesh_base.o amr_hierarchy.o amr_tagging.o elliptic_amr.o puncture_data.o utils_testsuite.o
test_amr.o: kinds.o mesh_base.o amr_hierarchy.o amr_tagging.o nr_evolve.o nr_options.o conformal_layout.o \
            matter_source.o awa_initial_data.o integrators.o nr_api.o utils_testsuite.o
constraint_solver.o: kinds.o mesh_cartesian.o conformal_layout.o matter_source.o evolve_conformal.o spacetime_grid.o utils_dft.o
test_constraints.o: kinds.o constraint_solver.o utils_testsuite.o
conformal_layout.o:
conformal_c.o: kinds.o conformal_layout.o
evolve_conformal.o: kinds.o mesh_base.o fd_operators.o dissipation.o conformal_layout.o conformal_c.o matter_source.o utils_matrix.o metric_analytic.o geom_c.o spacetime_grid.o nr_options.o gauge_prescribed.o boundary_conditions.o
test_z4.o: kinds.o mesh_base.o mesh_cartesian.o nr_evolve.o evolve_conformal.o conformal_layout.o awa_initial_data.o awa_analytic.o nr_options.o utils_testsuite.o
utils_matrix.o: kinds.o
fd_operators.o: kinds.o mesh_base.o nr_options.o
dissipation.o: kinds.o mesh_base.o nr_options.o fd_operators.o
integrators.o: kinds.o mesh_base.o nr_options.o
scalar_wave.o: kinds.o mesh_base.o fd_operators.o dissipation.o integrators.o nr_options.o boundary_conditions.o
geom_layout.o: kinds.o
geom_c.o: kinds.o geom_layout.o
metric_analytic.o: kinds.o nr_options.o
geometry_kernels.o: $(NRROOT)/src/generated/geometry_kernels.c $(NRROOT)/src/generated/geometry_kernels.h
test_bootstrap.o: kinds.o add_dp.o io.o utils_infiles.o utils_testsuite.o
test_mesh.o: kinds.o mesh_base.o mesh_cartesian.o utils_testsuite.o
test_bc.o: kinds.o mesh_base.o mesh_cartesian.o boundary_conditions.o evolve_conformal.o conformal_layout.o scalar_wave.o nr_options.o utils_testsuite.o
test_fd.o: kinds.o mesh_base.o mesh_cartesian.o fd_operators.o dissipation.o utils_testsuite.o
test_integrators.o: kinds.o integrators.o utils_testsuite.o
test_wave.o: kinds.o mesh_base.o mesh_cartesian.o scalar_wave.o fd_operators.o boundary_conditions.o nr_options.o utils_testsuite.o
test_geometry.o: kinds.o geom_c.o geom_layout.o metric_analytic.o mesh_base.o mesh_cartesian.o \
	fd_operators.o nr_options.o utils_testsuite.o
test_evolve.o: kinds.o mesh_cartesian.o nr_evolve.o nr_options.o spacetime_grid.o io.o utils_infiles.o utils_testsuite.o
test_bssn.o: kinds.o metric_analytic.o mesh_cartesian.o nr_evolve.o evolve_conformal.o conformal_layout.o spacetime_grid.o boundary_conditions.o awa_initial_data.o nr_options.o utils_testsuite.o
test_ghg.o: kinds.o mesh_cartesian.o nr_evolve.o evolve_ghg.o ghg_layout.o spacetime_grid.o nr_options.o utils_testsuite.o
test_awa.o: kinds.o mesh_cartesian.o nr_evolve.o awa_initial_data.o awa_analytic.o integrators.o nr_options.o utils_testsuite.o
test_bh.o: kinds.o mesh_cartesian.o nr_evolve.o evolve_conformal.o evolve_ghg.o boundary_conditions.o integrators.o nr_options.o utils_testsuite.o
test_flrw.o: kinds.o mesh_base.o mesh_cartesian.o nr_evolve.o nr_options.o matter_source.o utils_matrix.o integrators.o nr_api.o utils_testsuite.o
nrtest.o: io.o mpi_utils.o test_bootstrap.o test_mesh.o test_bc.o test_fd.o test_integrators.o test_wave.o test_geometry.o test_evolve.o test_bssn.o test_z4.o test_ghg.o test_awa.o test_bh.o test_flrw.o test_constraints.o \
        test_amr.o test_elliptic.o test_ttfield.o test_admtt.o
io.o: config.o
mpi_utils.o: io.o
utils_infiles.o:
utils_dft.o:
utils_testsuite.o: io.o mpi_utils.o