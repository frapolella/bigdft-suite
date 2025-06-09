AC_DEFUN([AX_FC_QUADRUPLE_KIND],
[
  AC_REQUIRE([AC_PROG_FC])
  AC_LANG_PUSH([Fortran])

  AC_MSG_CHECKING([whether selected_real_kind(33, 4931) returns a valid kind for quadruple precision])

  AC_COMPILE_IFELSE([
    AC_LANG_SOURCE([
      program test_quad
        implicit none
        integer, parameter :: f_quadruple = selected_real_kind(33, 4931)
        real(f_quadruple) :: x
        x = 1.0_f_quadruple
        print *, x
      end program test_quad
    ])
  ], [
    AC_MSG_RESULT([yes])
    AC_DEFINE([HAVE_QUADRUPLE_KIND], [1], [Define if selected_real_kind(33, 4931) is supported])
    ax_fc_quadruple_kind=yes
  ], [
    AC_MSG_RESULT([no])
    ax_fc_quadruple_kind=no
  ])

  AC_SUBST([ax_fc_quadruple_kind])
  AM_CONDITIONAL([HAVE_QUADRUPLE_KIND], [test "$ax_fc_quadruple_kind" = "yes"])

  AC_LANG_POP([Fortran])
])
