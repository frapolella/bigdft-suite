
## Process this file with automake to produce Makefile.in

# Main targets.
# ------------
dynlibdir           = $(libdir)
lib_LIBRARIES       = liborbs.a
module_DATA         = $(modules)
noinst_DATA         = insmod
dynlib_DATA         = $(liborbs_dyn)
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

liborbs_a_SOURCES = $(CONV_SOURCES) \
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
	scalar_product.f90 \
	rototranslations.f90 \
	initlocregs.f90 \
	reformatting.f90 \
	kernel_per_optim.f90 \
	kernel_slab_simple.f90 \
	precond_hyb.f90 \
	precond_slab.f90 \
	precond_per_optim.f90 \
	i-o.f90 \
	scalprod.f90 \
	precond.f90 \
	filterModule.f90 \
	convolutions.f90 \
	convolutions_aux.f90 \
	precondLinear.f90

if HAVE_LIBCONFIG
SUBDIRS=convolutions-c
endif

test_SOURCES = test.f90

liborbs_deps =
liborbs_library =
if BUILD_DYNAMIC_LIBS
liborbs_dyn = liborbs.so
liborbs_dynamic_library = liborbs.so.@BIGDFT_MINOR_VERSION@.0.@BIGDFT_MICRO_VERSION@
liborbs_soname_library = liborbs.so.@BIGDFT_MINOR_VERSION@
liborbs_deps += @LIB_BIGDFT_DEPS@
liborbs_library += $(liborbs_soname_library) $(liborbs_deps)
AM_LDFLAGS = @FC_RPATH@$(DESTDIR)$(dynlibdir)
else
liborbs_dyn =
liborbs_dynamic_library =
liborbs_soname_library =
liborbs_deps += @LIB_BIGDFT_DEPS@ @LINALG_LIBS@
liborbs_library += liborbs.a $(liborbs_deps)
endif

EXTRA_DIST = scalar_product-inc.f90 wpdot-inc.f90 v.inc v_long.inc v_17.inc

# Module files.
if CAPITALIZE
modules = BOUNDS.@MODULE_EXT@ \
	LOCREG_OPERATIONS.@MODULE_EXT@ \
	LOCREGS.@MODULE_EXT@ \
	REFORMATTING.@MODULE_EXT@ \
	ROTOTRANSLATIONS.@MODULE_EXT@ \
	COMPRESSION.@MODULE_EXT@ 
else
modules = bounds.@MODULE_EXT@ \
	locreg_operations.@MODULE_EXT@ \
	locregs.@MODULE_EXT@ \
	reformatting.@MODULE_EXT@ \
	rototranslations.@MODULE_EXT@ \
	compression.@MODULE_EXT@ 
endif

CLEANFILES = *.@MODULE_EXT@ liborbs.so*

AM_FCFLAGS = -I. -I$(srcdir) @LIB_ATLAB_CFLAGS@ @LIB_FUTILE_CFLAGS@

#check_PROGRAMS = locreg_test

#locreg_test_SOURCES = locreg_test.f90
#locreg_test_LDADD = -L$(builddir) -llocregs @LIB_FUTILE_LIBS@ @LINALG_LIBS@

test_LDADD = $(liborbs_library)

#dependencies
locregs.o: compression.o bounds.o
reformatting.o: locregs.o locreg_operations.o
bounds.o: compression.o
locreg_operations.o: locregs.o precisions.o
locregs_basics.o: bounds.o locreg_operations.o locregs.o compression.o precisions.o
daubisf.o: locregs.o locreg_operations.o precisions.o
test.o: locregs.o
rototranslations.o: precisions.o
initlocregs.o: locregs.o precisions.o errors.o
reformatting.o: bounds.o locreg_operations.o locregs.o rototranslations.o precisions.o
locregs.o: bounds.o compression.o precisions.o
potential.o: locreg_operations.o precisions.o
compression.o: precisions.o errors.o
un-compress.o: locregs.o compression.o precisions.o
scalar_product.o: precisions.o

convolut_new_per.o: precisions.o
combined_shrink_optim.o: precisions.o
convolut_optim_slab.o: precisions.o
growshrink_hyb_common.o: precisions.o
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
precond_hyb.o: precisions.o
precond_slab.o: precisions.o
precond_per_optim.o: precisions.o
precond.o: precisions.o locregs.o locreg_operations.o
i-o.o: precisions.o bounds.o compression.o
scalprod.o: precisions.o
convolutions_aux.o: filterModule.o precisions.o locreg_operations.o
convolutions.o: precisions.o
precondLinear.o: precisions.o locregs.o locreg_operations.o profiling.o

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

liborbs.so.@BIGDFT_MINOR_VERSION@: $(liborbs_dynamic_library)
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
