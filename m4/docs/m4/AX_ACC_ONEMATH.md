# AX_ACC_ONEMATH

**Defined in**: `acc.m4`  
**Macro Type**: `AC_DEFUN`

## Purpose

This macro detects the presence of the OneMath numerical library (`libonemath.so`) and conditionally enables its use within the build system. If found, the macro defines preprocessor flags and activates an Automake conditional.

---

## Arguments

- `--enable-onemath`  
  Enables optional support for the OneMath library (default: disabled). When enabled, this macro will try to find and link `libonemath`.

---

## Behavior

1. Initializes:
   - `ax_have_acc_onemath="no"` by default unless explicitly enabled.

2. If `--enable-onemath` is passed:
   - Uses `AC_CHECK_LIB(onemath, some_onemath_function)` to test for the presence of the OneMath library.
   - If found:
     - Sets `ax_have_acc_onemath="yes"`
     - Defines the preprocessor macro `HAVE_ONEMATH`
     - Enables the Automake conditional `USE_ONEMATH`
   - Otherwise:
     - Leaves the conditional disabled and emits a status message.

---

## Output Variables

| Variable        | Description                                               |
|------------------|-----------------------------------------------------------|
| `HAVE_ONEMATH`   | Defined if the OneMath library is found                   |
| `USE_ONEMATH`    | Automake conditional to include/exclude OneMath features  |

---

## Notes

- The library is detected using the standard Autoconf `AC_CHECK_LIB` mechanism.
- The test function `some_onemath_function` should be replaced with a real symbol from the OneMath library.
- This macro is useful when OneMath support is optional but beneficial for performance or features.


AC_DEFUN([AX_ACC_ONEMATH], [
dnl Enable support for the OneMath library if available
  ax_have_acc_onemath="no"

  AC_ARG_ENABLE(onemath,
    AS_HELP_STRING([--enable-onemath], [Use OneMath library if available (default: no)]),
    [ax_have_acc_onemath=$enableval],
    [ax_have_acc_onemath="no"]
  )

  if test "x$ax_have_acc_onemath" = "xyes"; then
    AC_MSG_CHECKING([for OneMath library])
    AC_CHECK_LIB([onemath], [some_onemath_function],
      [ax_have_acc_onemath="yes"],
      [ax_have_acc_onemath="no"]
    )
    AC_MSG_RESULT([$ax_have_acc_onemath])
  fi

  if test "x$ax_have_acc_onemath" = "xyes"; then
    AC_DEFINE([HAVE_ONEMATH], [1], [Define if OneMath library is available])
  fi

  AM_CONDITIONAL([USE_ONEMATH], [test "x$ax_have_acc_onemath" = "xyes"])
])

