# Not To be installed:
noinst_LIBRARIES = libbigpoly.a
module_DATA      = $(modules)

# Code source.

mod_src = bigpolymodule.f90 bigpolyiomodule.f90 conversionmodule.f90 \
          solversmodule.f90

libbigpoly_a_SOURCES = $(mod_src)

# Module files.
if CAPITALIZE
modules = BIGPOLYMODULE.@MODULE_EXT \
          BIGPOLYIOMODULE.@MODULE_EXT \
          CONVERSIONMODULE.@MODULE_EXT@ \
          SOLVERSMODULE.@MODULE_EXT
else
modules = bigpolymodule.@MODULE_EXT@ \
		      bigpolyiomodule.@MODULE_EXT@ \
          conversionmodule.@MODULE_EXT@ \
          solversmodule.@MODULE_EXT@
endif

CLEANFILES = *.@MODULE_EXT@

AM_FCFLAGS = -I. -I$(srcdir) @LIB_FUTILE_CFLAGS@ @MPI_INCLUDE@ \
             -I$(top_builddir)/includes

#dependencies
$(modules): $(libbigpoly_a_OBJECTS)
conversionmodule.o:
bigpolymodule.o:
bigpolyiomodule.o: conversionmodule.o
solversmodule.o: conversionmodule.o

# Copy modules in a common include directory.
all: all-am insmod
install: install-am insmod
check: check-am insmod
insmod: libbigpoly.a
	test -e "$(top_builddir)/includes" || $(INSTALL) -d -m 755 \
	  $(top_builddir)/includes
	for mod in "$(modules)" ; do \
	  $(INSTALL) -m 644  $$mod $(top_builddir)/includes ; \
	done
