## Process this file with automake to produce Makefile.in

#SHORT_CHECK = PS_Check.out.yaml PS_Check.out.yaml.report
#LONG_CHECK = $(SHORT_CHECK)

include $(srcdir)/../check.mk

#EXTRA_DIST = PS_Check.ref.yaml tols.yaml

check_PROGRAMS = PS_Integral gaussian gaussian2D gaussian3D

AM_FCFLAGS = -I$(top_builddir)/includes -I. @LIBABINIT_INCLUDE@ @LIB_XC_CFLAGS@  @MPI_INCLUDE@
AM_LDFLAGS = -L$(top_builddir)/src
if BUILD_DYNAMIC_LIBS
AM_LDFLAGS += -Wl,-rpath=$(abs_top_builddir)/src -Wl,-rpath=$(DESTDIR)$(libdir)
bigdft_library = $(top_builddir)/src/libbigdft-1.so.@BIGDFT_MINOR_VERSION@ @LIB_BIGDFT_DEPS@
else
bigdft_library = $(top_builddir)/src/libbigdft-1.a @LIB_BIGDFT_DEPS@
endif

PS_Integral_SOURCES = PS_Integral.f90 fisf.f90
PS_Integral_LDADD = $(bigdft_library)  # @LIB_PSOLVER_LIBS@ @LIB_FUTILE_LIBS@ @LINALG_LIBS@

gaussian_SOURCES = gaussian.f90 gaussdaub.f90
gaussian_LDADD = $(bigdft_library) # @LIB_PSOLVER_LIBS@ @LIB_FUTILE_LIBS@ @LINALG_LIBS@

gaussian2D_SOURCES = gaussian2D.f90
gaussian2D_LDADD = $(bigdft_library) # @LIB_PSOLVER_LIBS@ @LIB_FUTILE_LIBS@ @LINALG_LIBS@

gaussian3D_SOURCES = gaussian3D.f90
gaussian3D_LDADD = $(bigdft_library) # @LIB_PSOLVER_LIBS@ @LIB_FUTILE_LIBS@ @LINALG_LIBS@

CLEANFILES = fldiff.report.yaml

gaussian.o: gaussdaub.o
