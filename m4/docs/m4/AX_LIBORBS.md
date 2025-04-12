# AX_LIBORBS

**Defined in**: `liborbs.m4`  
**Macro Type**: `AC_DEFUN`

## Purpose

This macro detects and enables support for the LIBORBS library, which provides orbital descriptor tools. It checks for correct compilation and linking using the AX_PACKAGE framework and ensures that its dependencies are correctly configured.

---

## Arguments

As a wrapper for `AX_PACKAGE`, it supports:

- `--with-LIBORBS-libs`: Linker flags for LIBORBS (e.g., `-lorbs`)
- `--with-LIBORBS-incs`: Include/module paths for LIBORBS headers

---

## Behavior

1. Requires:
   - `AX_FLIB`, `AX_LINALG`, and `AX_ATLAB`
2. Calls `AX_PACKAGE` to:
   - Require version: 0.1
   - Link with `-lorbs` plus `$LIB_ATLAB_LIBS $LIB_FUTILE_LIBS $LINALG_LIBS`
   - Use include flags from `$LIB_FUTILE_CFLAGS`
   - Compile a Fortran test that:
     - Uses the `compression` module
     - Declares a `wavefunctions_descriptors` type
     - Calls the subroutine `daub_to_isf()`
   - Link against a test call to `daub_to_isf()`
3. If detection succeeds:
   - Sets: `LIB_LIBORBS_CFLAGS`, `LIB_LIBORBS_LIBS`, `LIB_LIBORBS_DYNAMIC_LIBS`
   - Defines `ax_have_LIBORBS="yes"`
4. If not found:
   - Stops configuration with:
     ```sh
     AC_MSG_ERROR([Liborbs library not found, cannot proceed.])
     ```

---

## Output Variables

| Variable               | Description                                                          |
|--------------------------|----------------------------------------------------------------------|
| `LIB_LIBORBS_CFLAGS`     | Include flags for the LIBORBS modules                                |
| `LIB_LIBORBS_LIBS`       | Linker flags for LIBORBS and its dependencies                        |
| `LIB_LIBORBS_DYNAMIC_LIBS` | Expected dynamic libraries (used for static/dynamic comparison)   |
| `ax_have_LIBORBS`        | Internal status variable set to "yes" if LIBORBS was found          |

---

## Notes

- LIBORBS relies heavily on ATLAB and FUTILE for Fortran module integration.
- This macro fails hard if LIBORBS is not detected.
- A clean Fortran test using module-based descriptors ensures validity at both compile and link stages.
