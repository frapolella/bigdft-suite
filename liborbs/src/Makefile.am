
## Process this file with automake to produce Makefile.in

# Main targets.
# ------------
dynlibdir           = $(libdir)
lib_LIBRARIES       = liborbs.a
module_DATA         = $(modules)
noinst_DATA         = insmod
dynlib_DATA         = $(liborbs_dynamic_library)
noinst_PROGRAMS     = test

if USE_OPTI_CONVOLUT
CONV_SOURCES = combined_shrink_optim.f90 \
	combined_grow_optim.f90 \
	growshrink_hyb_optim.f90 \
	convolut_ib_optim.f90 \
	conv_per_optim.f90 \
	convolut_optim_per.f90 \
	convolut_optim_slab.f90
else
CONV_SOURCES = combined_shrink_simple.f90 \
	combined_grow_simple.f90 \
	growshrink_hyb_simple.f90 \
	convolut_ib_simple.f90 \
	conv_per_simple.f90 \
	convolut_simple_per.f90 \
	convolut_simple_slab.f90
endif

if USE_OCL
include_HEADERS = liborbs_utils.h liborbs_ocl.h Uncompress.h Wavelet.h MagicFilter.h Reduction.h Kinetic.h Preconditioner.h Hamiltonian.h Density.h
OCL_SOURCES = liborbs_utils.h utils.c liborbs_ocl.h \
	Wavelet_Generator.cpp Wavelet_Generator.h \
	Uncompress.c Uncompress.h \
	Wavelet.c Wavelet.h \
	Reduction.c Reduction.h \
	Reduction_Generator.cpp Reduction_Generator.h \
	MagicFilter.c MagicFilter.h \
	MagicFilter_Generator.cpp MagicFilter_Generator.h \
	Kinetic.c Kinetic.h \
	Kinetic_Generator.cpp Kinetic_Generator.h \
	Kinetic_k_Generator.cpp Kinetic_k_Generator.h \
	Preconditioner.c Preconditioner.h \
	Hamiltonian.c Hamiltonian.h \
	Density.c Density.h
OCL_CPPFLAGS = @OCL_INCLUDE@
else
OCL_SOURCES = utils_fake.c
endif

liborbs_a_SOURCES = $(CONV_SOURCES) \
	$(OCL_SOURCES) \
	manager.f90 \
	views.f90 \
	operators.f90 \
	wavefunction.f90 \
	profiling.f90 \
	precisions.f90 \
	errors.f90 \
	growshrink.f90 \
	growshrink_hyb_common.f90 \
	conv_per_common.f90 \
	convolut_simple_per_k.f90 \
	convolut_simple_slab_k.f90 \
	convolut_common_slab.f90 \
	convolut_common_per.f90 \
        convolut_common_wire.f90 \
	convolut_new_per.f90 \
	potential.f90 \
	daubisf.f90 \
	un-compress.f90 \
	compression.f90 \
	locregs.f90 \
	locreg_operations.f90 \
	locregs_basics.f90 \
	bounds.f90 \
	workarrays.f90 \
	scalar_product.f90 \
	rototranslations.f90 \
	initlocregs.f90 \
	reformatting.f90 \
	kernel_per_optim.f90 \
	kernel_slab_simple.f90 \
	precond_slab.f90 \
	precond_per_optim.f90 \
	scalprod.f90 \
	gauss.f90 \
	precond.f90 \
	io.f90 \
	filterModule.f90 \
	convolutions.f90 \
	convolutions_aux.f90

if HAVE_LIBCONFIG
SUBDIRS=convolutions-c
endif

test_SOURCES = test.f90

liborbs_deps =
liborbs_library =
if BUILD_DYNAMIC_LIBS
liborbs_dyn = liborbs.so
liborbs_dynamic_library = liborbs.so.0.0.1
liborbs_soname_library = liborbs.so.0
liborbs_deps += @LIB_ORBS_DEPS@
liborbs_library += $(liborbs_soname_library) $(liborbs_deps)
AM_LDFLAGS = @FC_RPATH@$(DESTDIR)$(dynlibdir)
else
liborbs_dyn =
liborbs_dynamic_library =
liborbs_soname_library =
liborbs_deps += @LIB_ORBS_DEPS@ @LINALG_LIBS@
liborbs_library += liborbs.a $(liborbs_deps)
endif

EXTRA_DIST = scalar_product-inc.f90 wpdot-inc.f90 v.inc v_long.inc v_17.inc recs16.inc sym_16.inc

# Module files.
if FC_MOD_CAPITALIZE
modules = \
	BOUNDS.@FC_MOD_EXT@ \
	LOCREG_OPERATIONS.@FC_MOD_EXT@ \
	LOCREGS.@FC_MOD_EXT@ \
	REFORMATTING.@FC_MOD_EXT@ \
	ROTOTRANSLATIONS.@FC_MOD_EXT@ \
	COMPRESSION.@FC_MOD_EXT@ \
	LIBORBS_FUNCTIONS.@FC_MOD_EXT@ \
	LIBORBS_WORKARRAYS.@FC_MOD_EXT@ \
	LIBORBS_MANAGER.@FC_MOD_EXT@ \
	LIBORBS_VIEWS.@FC_MOD_EXT@ \
	LIBORBS_OPERATORS.@FC_MOD_EXT@ \
	LIBORBS_PRECISIONS.@FC_MOD_EXT@ \
	LIBORBS_IO.@FC_MOD_EXT@ \
	LIBORBS_POTENTIALS.@FC_MOD_EXT@
else
modules = \
    bounds.@FC_MOD_EXT@ \
	locreg_operations.@FC_MOD_EXT@ \
	locregs.@FC_MOD_EXT@ \
	reformatting.@FC_MOD_EXT@ \
	rototranslations.@FC_MOD_EXT@ \
	compression.@FC_MOD_EXT@ \
	liborbs_functions.@FC_MOD_EXT@ \
	liborbs_workarrays.@FC_MOD_EXT@ \
	liborbs_manager.@FC_MOD_EXT@ \
	liborbs_views.@FC_MOD_EXT@ \
	liborbs_operators.@FC_MOD_EXT@ \
	liborbs_precisions.@FC_MOD_EXT@ \
	liborbs_io.@FC_MOD_EXT@ \
	liborbs_potentials.@FC_MOD_EXT@
endif

CLEANFILES = *.@FC_MOD_EXT@ liborbs.so*

AM_FCFLAGS = -I. -I$(srcdir) @LIB_ATLAB_CFLAGS@ @LIB_FUTILE_CFLAGS@
AM_CPPFLAGS = $(OCL_CPPFLAGS)
AM_CFLAGS = -Wall -Wno-deprecated-declarations

test_LDADD = $(liborbs_library)

#dependencies
locregs.o: compression.o bounds.o profiling.o errors.o
reformatting.o: locregs.o locreg_operations.o
bounds.o: compression.o
locreg_operations.o: locregs.o precisions.o potential.o workarrays.o
locregs_basics.o: bounds.o locreg_operations.o locregs.o compression.o precisions.o
daubisf.o: compression.o locregs.o workarrays.o precisions.o
test.o: locregs.o
rototranslations.o: precisions.o
initlocregs.o: locregs.o precisions.o errors.o
reformatting.o: bounds.o locreg_operations.o locregs.o rototranslations.o precisions.o
locregs.o: bounds.o compression.o precisions.o profiling.o
potential.o: precisions.o locregs.o
compression.o: precisions.o errors.o
un-compress.o: locregs.o compression.o precisions.o
scalar_product.o: precisions.o
io.o: locregs.o precisions.o errors.o wavefunction.o
manager.o: locregs.o workarrays.o
views.o: locregs.o locreg_operations.o manager.o
operators.o: views.o manager.o
wavefunction.o: locregs.o locreg_operations.o potential.o manager.o views.o operators.o
workarrays.o: precisions.o errors.o locregs.o bounds.o
gauss.o: precisions.o recs16.inc sym_16.inc errors.o

convolut_new_per.o: precisions.o locregs.o
combined_shrink_optim.o: precisions.o
convolut_optim_slab.o: precisions.o
growshrink_hyb_common.o: precisions.o bounds.o
convolut_simple_slab.o: precisions.o
growshrink_hyb_simple.o: precisions.o
conv_per_optim.o: precisions.o
combined_shrink_simple.o: precisions.o
combined_grow_optim.o: precisions.o
convolut_simple_per.o: precisions.o
convolut_common_per.o: precisions.o
convolut_optim_per.o: precisions.o
convolut_ib_simple.o: precisions.o
conv_per_common.o: precisions.o
convolut_simple_slab_k.o: precisions.o
conv_per_simple.o: precisions.o
growshrink.o: precisions.o
convolut_common_slab.o: precisions.o
combined_grow_simple.o: precisions.o
convolut_simple_per_k.o: precisions.o
growshrink_hyb_optim.o: precisions.o
convolut_common_wire.o: precisions.o
convolut_ib_optim.o: precisions.o

kernel_per_optim.o: precisions.o
kernel_slab_simple.o: precisions.o
precond_hyb.o: precisions.o locregs.o
precond_slab.o: precisions.o locregs.o
precond_per_optim.o: precisions.o locregs.o
precond.o: precisions.o locregs.o locreg_operations.o potential.o
scalprod.o: precisions.o
convolutions_aux.o: filterModule.o precisions.o locreg_operations.o profiling.o
convolutions.o: precisions.o

$(modules): $(liborbs_a_OBJECTS)

# Copy modules in a common include directory.
insmod: $(modules)
	test -e "$(top_builddir)/includes" || $(INSTALL) -d -m 755 $(top_builddir)/includes
	for mod in "$(modules)" ; do \
	  $(INSTALL) -m 644  $$mod $(top_builddir)/includes ; \
	done

$(liborbs_dynamic_library): $(liborbs_a_OBJECTS)
	$(FC) $(FCFLAGS) -shared $(LDFLAGS) $(AM_LDFLAGS) -Wl,-soname=$(liborbs_soname_library) -o $@ $(liborbs_a_OBJECTS) $(liborbs_deps)
	@chmod a+x $@

liborbs.so.0: $(liborbs_dynamic_library)
	ln -fs $^ $@

liborbs.so: $(liborbs_dynamic_library)
	ln -fs $^ $@

install-data-hook:
	if test -n "$(liborbs_dynamic_library)" ; then \
	  cd $(DESTDIR)$(dynlibdir) ; \
	  chmod a+x $(liborbs_dynamic_library) ; \
	  ln -fs $(liborbs_dynamic_library) $(liborbs_soname_library) ; \
	  ln -fs $(liborbs_soname_library) liborbs.so ; \
	fi
