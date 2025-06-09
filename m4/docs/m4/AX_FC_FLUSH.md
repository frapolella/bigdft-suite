# AX_FC_FLUSH and _ABI_CHECK_FC_FLUSH

**AX_FC_FLUSH** defined in: `flush.m4`  
**_ABI_CHECK_FC_FLUSH** defined in: `fortran.m4`  
**Macro Type**: `AC_DEFUN`

## Purpose

These macros determine whether the Fortran compiler supports the `FLUSH` statement, which is used to flush I/O buffers during execution. This is a useful feature for real-time debugging or data streaming in scientific applications.

---

## AX_FC_FLUSH

This macro checks whether the Fortran compiler supports the `FLUSH` statement by attempting to compile a minimal program.

### Behavior

1. Saves current `FCFLAGS`.
2. Attempts to compile the following Fortran source:

```fortran
program main
  flush(6)
end program
```

3. If successful:
   - Sets `ax_fc_have_flush="yes"`
   - Defines `HAVE_FLUSH` via `AC_DEFINE`
4. If not:
   - Sets `ax_fc_have_flush="no"`
5. Restores `FCFLAGS`.

### Output Variables

| Variable           | Description                                  |
|--------------------|----------------------------------------------|
| `ax_fc_have_flush` | Internal yes/no flag                         |
| `HAVE_FLUSH`       | Defined if flush support is detected         |

---

## _ABI_CHECK_FC_FLUSH

This macro is invoked internally by `ABI_PROG_FC`. It performs the same check as `AX_FC_FLUSH`, but defines a lower-level shell variable `fc_have_flush`.

### Behavior

- Attempts to compile a program using `flush(6)`
- If successful:
  - Sets `fc_have_flush=yes`

### Comparison

| Feature              | AX_FC_FLUSH         | _ABI_CHECK_FC_FLUSH   |
|----------------------|---------------------|------------------------|
| Output               | `ax_fc_have_flush`  | `fc_have_flush`        |
| Public AC_DEFINE     | `HAVE_FLUSH`        | none                   |
| Standalone?          | Yes                 | No, used internally    |

---

## Source: AX_FC_FLUSH

```m4
AC_DEFUN([AX_FC_FLUSH],
[
  AC_MSG_CHECKING([for flush(6) in Fortran.])

  AC_LANG_PUSH(Fortran)
  AC_REQUIRE([AC_PROG_FC])

  cat > flushtest.f90 <<EOF
program test_flush

  implicit none

  write(*,"(A)") "yes"
  flush(6)

end program test_flush
EOF
  cat > flushtest_sub.f90 <<EOF
program test_flush

  implicit none

  write(*,"(A)") "yes"
  call flush(6)

end program test_flush
EOF
  dnl Assume first that it should compile and run.
  ax_fc_flush="no"
  ac_try='$FC $FCFLAGS $LDFLAGS -o flushtest.x flushtest.f90 $LIBS 1>&AC_FD_CC'
  if AC_TRY_EVAL(ac_try); then
    ac_try=""
    ax_fc_flush=`./flushtest.x 2> /dev/null`;
    if test "$?" != 0 ; then
      ax_fc_flush="no"
    fi
   fi
  dnl Assume second that it should compile and run with Intel option.
  FCFLAGS_SVG="$FCFLAGS"
  if test x"$ax_fc_flush" == x"no" ; then
    FCFLAGS="$FCFLAGS -assume noold_unit_star"
    ac_try='$FC $FCFLAGS $LDFLAGS -o flushtest.x flushtest.f90 $LIBS 1>&AC_FD_CC'
    if AC_TRY_EVAL(ac_try); then
      ac_try=""
      ax_fc_flush=`./flushtest.x 2> /dev/null`;
      if test "$?" != 0 ; then
        ax_fc_flush="no"
      fi
    fi
  fi
  if test x"$ax_fc_flush" != x"yes" ; then
    FCFLAGS="$FCFLAGS_SVG"
  fi
  dnl Assume third that it should compile to have it.
  if test x"$ax_fc_flush" == x"no" ; then
    ac_try='$FC $FCFLAGS $LDFLAGS -o flushtest.x flushtest.f90 $LIBS 1>&AC_FD_CC'
    if AC_TRY_EVAL(ac_try); then
      ax_fc_flush="yes"
    fi
  fi
  if test x"$ax_fc_flush" == x"yes" ; then
  AC_DEFINE([HAVE_FC_FLUSH], [1], [Flush(6) can be used safely in fortran])
  fi
  AM_CONDITIONAL([HAVE_FC_FLUSH], [test x"$ax_fc_flush" == x"yes"])
  dnl then assume that flush is a subroutine
  ax_fc_flush_sub="no"
  if test x"$ax_fc_flush" == x"no" ; then
    ac_try='$FC $FCFLAGS $LDFLAGS -o flushtest.x flushtest_sub.f90 $LIBS 1>&AC_FD_CC'
    if AC_TRY_EVAL(ac_try); then
      ac_try=""
      ax_fc_flush=`./flushtest.x 2> /dev/null`;
      if test "$?" == 0 ; then
        ax_fc_flush_sub="yes"
      fi
    fi
  fi
  rm -f flushtest*
  if test x"$ax_fc_flush_sub" == x"yes" ; then
    AC_DEFINE([HAVE_FC_FLUSH_SUB], [1], [call flush(6) can be used safely in fortran])
  fi
  AM_CONDITIONAL([HAVE_FC_FLUSH_SUB], [test x"$ax_fc_flush_sub" == x"yes"])
  AC_LANG_POP(Fortran)

  AC_MSG_RESULT([$ax_fc_flush])
])
```

---

## Source: _ABI_CHECK_FC_FLUSH
```m4
AC_DEFUN([_ABI_CHECK_FC_FLUSH],
[dnl Init
 fc_has_flush="no"

 AC_MSG_CHECKING([whether the Fortran compiler accepts flush()])

 dnl Try to compile a program calling flush()
 AC_LANG_PUSH([Fortran])
 AC_LINK_IFELSE([AC_LANG_PROGRAM([],
  [[
      call flush()
  ]])], [fc_has_flush="yes"])
 AC_LANG_POP()

 if test "${fc_has_flush}" = "yes"; then
  AC_DEFINE([HAVE_FC_FLUSH],1,
   [Define to 1 if your Fortran compiler supports flush()])
 fi

 AC_MSG_RESULT(${fc_has_flush})
]) # _ABI_CHECK_FC_FLUSH
```
