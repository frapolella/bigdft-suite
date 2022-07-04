SUBDIRS = unit-tests

LOG_DRIVER = $(prefix)/bin/f_regtest_driver.py
TESTS = libconv

check_PROGRAMS = libconv

libconv_SOURCES = libconv.f90
libconv_LDADD = $(top_builddir)/liborbs/src/liborbs.a @LIB_ATLAB_LIBS@ @LIB_FUTILE_LIBS@

AM_FCFLAGS = -I$(top_builddir)/liborbs/src @LIB_ATLAB_CFLAGS@ @LIB_FUTILE_CFLAGS@
if BUILD_DYNAMIC_LIBS
AM_LDFLAGS = @FC_RPATH@$(prefix)/lib
endif
