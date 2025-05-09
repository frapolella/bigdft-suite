# -*- Autoconf -*-
dnl ########################################################################
dnl # AX_PACKAGE(PACKAGE, VERSION, DEFAULT_LIBS, FALLBACK_LIBS,           #
dnl #            DEFAULT_INC, MODULE_TEST_SOURCE, LINK_TEST_BODY,         #
dnl #            LANGUAGE, PKG_CONFIG_NAME, LINK_TEST_HEADERS)            #
dnl #                                                                      #
dnl # Generic macro to find and configure an external library or module.  #
dnl # It performs the following steps:                                    #
dnl # 1. Parses --with-PACKAGE-libs and --with-PACKAGE-incs               #
dnl # 2. Attempts pkg-config detection (if available)                     #
dnl # 3. Compiles a test source for module availability                   #
dnl # 4. Links a test program to verify linker flags                      #
dnl # 5. Determines whether linking is static or dynamic                  #
dnl #                                                                      #
dnl # Parameters:                                                         #
dnl #   $1  PACKAGE: Name of the package (e.g., LCV)                      #
dnl #   $2  VERSION: Minimum version (e.g., 1.0)                          #
dnl #   $3  DEFAULT_LIBS: Default linker flags (e.g., -llcv)             #
dnl #   $4  FALLBACK_LIBS: Additional flags if static case fails         #
dnl #   $5  DEFAULT_INC: Default include flags (e.g., -I/usr/include)    #
dnl #   $6  MODULE_TEST_SOURCE: Code snippet to check module             #
dnl #   $7  LINK_TEST_BODY: Code snippet to link against lib             #
dnl #   $8  LANGUAGE: Fortran/C/etc. (default: Fortran)                  #
dnl #   $9  PKG_CONFIG_NAME: Optional pkg-config name (default: lcv)     #
dnl #   $10 LINK_TEST_HEADERS: Optional headers used in link test        #
dnl #                                                                      #
dnl # Output Variables:                                                  #
dnl #   LIB_<PACKAGE>_CFLAGS: include flags                              #
dnl #   LIB_<PACKAGE>_LIBS: linker flags                                 #
dnl #   LIB_<PACKAGE>_DYNAMIC_LIBS: default libs                         #
dnl #   ax_<package>_static: yes if static link, no otherwise            #
dnl # These are AC_SUBST'd for use in Makefile.am                        #
dnl ########################################################################
#
# Copyright (c) 2016 BigDFT Group (Luigi Genovese, Damien Caliste)
# All rights reserved.
#
# This file is part of the BigDFT software package. For license information,
# please see the COPYING file in the top-level directory of the BigDFT source
# distribution.
# Usage AX_PACKAGE(NAME,version,soname,staticlinkline,cflags,compileprogram,linkroutine)
# (example of Psolver
# AX_PACKAGE([PSOLVER],[1.8],[-lPSolver-1],[$LINALG_LIBS $LIB_FUTILE_LIBS],[$LIB_FLIB_CFLAGS],
#[program main
#    use psbase
#    use box
#    use iobox
#    use psbox
#    use poisson_solver
#
#    write(*,*) PS_getVersion()
#  end program],
#[
#  use Poisson_solver
#
#  type(coulomb_operator) :: kernel
#  real(dp), dimension(9) :: rhopot, potion
#  real(gp) :: eh
#
#  call H_Potential("G", kernel, rhopot, potion, eh, 0._dp, .false.)]
#
AC_DEFUN([AX_PACKAGE],
[dnl Test for Generic Package
  define([lcv],[translit([[$1]], [A-Z], [a-z])])
  AC_ARG_WITH(lcv-libs, AS_HELP_STRING([--with-lcv-libs], [Give the linker flags for external lcv library (default = None, use absolute path).]), [ax_$1_libs=$withval], [ax_$1_libs=])
  AC_ARG_WITH(lcv-incs, AS_HELP_STRING([--with-lcv-incs], [Give the compiler include flags for external lcv headers/modules (default = None, use absolute path).]), [ax_$1_incdir=$withval], [ax_$1_incdir=])


  dnl try first with pkg-config
  PKG_CHECK_MODULES([$1],
                    [m4_default([$9], [lcv]) >= $2],
                    [ax_have_$1=yes],
                    [ax_have_$1=no])
  if test "$ax_have_$1" = "yes" ; then
    LIB_$1_CFLAGS="$$1_CFLAGS $ax_$1_incdir"
    LIB_$1_LIBS=$$1_LIBS
    AC_MSG_CHECKING([for $1 LIBS])
    AC_MSG_RESULT("LIB_$1_LIBS= $LIB_$1_LIBS")
    AC_MSG_CHECKING([for $1 CFLAGS])
    AC_MSG_RESULT("LIB_$1_CFLAGS= $LIB_$1_CFLAGS")
  fi

  dnl try by hand search if failed
  if test "$ax_have_$1" != "yes" ; then
    dnl Test the modules for compilation

    AC_LANG_PUSH(m4_default([$8], [Fortran]))
    AC_REQUIRE([AC_PROG_FC])
    dnl AC_REQUIRE([PKG_PROG_PKG_CONFIG])

    dnl Test the modules for compilation
    AC_MSG_CHECKING([for lcv modules])
    _AC_LANG_PREFIX[]FLAGS_SVG=$_AC_LANG_PREFIX[]FLAGS
    if test -n "$ax_$1_incdir" ; then
      _AC_LANG_PREFIX[]FLAGS="$_AC_LANG_PREFIX[]FLAGS $ax_$1_incdir"
    elif test -n "$5" ; then
      ax_$1_incdir="$ax_$1_incdir $5"
      _AC_LANG_PREFIX[]FLAGS="$_AC_LANG_PREFIX[]FLAGS $ax_$1_incdir"
    fi
    AC_COMPILE_IFELSE([AC_LANG_SOURCE([[$6]])], with$1mod=yes, with$1mod=no)
    AC_MSG_RESULT($with$1mod)

    dnl Test the library.
    AC_MSG_CHECKING([for lcv library])
    LIBS_SVG=$LIBS
    if test -z "$ax_$1_libs" ; then
      ax_$1_libs="$3"
    fi
    LIBS="$ax_$1_libs $LIBS_SVG"
    AC_LINK_IFELSE(
      [AC_LANG_PROGRAM([$10], [[$7]])],
      [ax_have_$1=yes],
      [ax_have_$1=no])
    if test $ax_have_$1 != "yes" ; then
      dnl Static case, need to link with additional libs.
      ax_$1_libs="$ax_$1_libs $4"
      LIBS="$ax_$1_libs $LIBS_SVG"
      AC_LINK_IFELSE(
        [AC_LANG_PROGRAM([$10], [[$7]])],
        [ax_have_$1=yes],
        [ax_have_$1=no])
    fi
    AC_MSG_RESULT($ax_have_$1)

    LIBS=$LIBS_SVG
    FCFLAGS=$FCFLAGS_SVG
    AC_LANG_POP(m4_default([$8], [Fortran]))

    if test "$ax_have_$1" = "yes" -a "$with$1mod" = "yes" ; then
      LIB_$1_CFLAGS=$ax_$1_incdir
      LIB_$1_LIBS=$ax_$1_libs
      ax_have_$1="yes"
    else
      ax_have_$1="no"
    fi
    AC_MSG_CHECKING([for $1 LIBS])
    AC_MSG_RESULT("LIB_$1_LIBS= $LIB_$1_LIBS (provided $ax_$1_libs)")
    AC_MSG_CHECKING([for $1 CFLAGS])
    AC_MSG_RESULT("LIB_$1_CFLAGS= $LIB_$1_CFLAGS (provided $ax_$1_incdir)")
  fi

  dnl eventually control if the library is statically linked or not
  AC_MSG_CHECKING([for statical library version of $1])
  LIB_$1_DYNAMIC_LIBS="$3"
  dnl Remove -L in detected LIBS to make comparison independant on -Llibdir,
  dnl and ignore the pattern glib in the libraries.
  dnl Good luck.
  ax_libs_alone=""
  for word in $LIB_$1_LIBS ; do
    case $word in
      -L*) ;;
      -lglib*) ;;
      *) if test -z "$ax_libs_alone" ; then ax_libs_alone=$word; else ax_libs_alone="$ax_libs_alone $word" ; fi ;;
    esac
  done
  if test "$ax_libs_alone" = "$LIB_$1_DYNAMIC_LIBS"; then
    ax_$1_static="no"
  else
    ax_$1_static="yes"
  fi
  AC_MSG_RESULT("$ax_$1_static")

  AC_SUBST(LIB_$1_CFLAGS)
  AC_SUBST(LIB_$1_LIBS)
  AC_SUBST(LIB_$1_DYNAMIC_LIBS)
])
