# AX_BIGDFT

**Defined in**: `bigdft.m4`  
**Macro Type**: `AC_DEFUN`

## Purpose

This macro detects and enables support for the BigDFT scientific software library (version 1.9 or later). It performs checks for the presence of the required libraries and Fortran modules, ensuring that all dependencies are correctly linked and usable at compile time.

BigDFT is a DFT (Density Functional Theory) code used for electronic structure simulations. This macro enables seamless integration of its components into a larger software stack.

---

## Arguments

AX_BIGDFT uses the `AX_PACKAGE` framework, so it supports:

- `--with-BIGDFT-libs`: Manually specify linker flags, e.g., `-L/path -lbigdft-1`
- `--with-BIGDFT-incs`: Specify include paths, e.g., `-I/path/to/bigdft/modules`

---

## Behavior

1. Requires the following dependency macros to be invoked first:
   - `AX_FLIB`, `AX_LINALG`, `AX_MPI`, `AX_PSOLVER`
2. Calls `AX_PACKAGE` to:
   - Require version 1.9 or higher of BigDFT
   - Link against: `-lbigdft-1` and also:
     `-labinit -lxcf90 -lxc -lGaIn -lCheSS-1`  
     plus any required linker flags from:
     `$LIB_PSOLVER_LIBS $LIB_CHESS_LIBS $LIB_FUTILE_LIBS $LINALG_LIBS`
   - Include flags: `$LIB_FUTILE_CFLAGS $LIB_PSOLVER_CFLAGS`
   - Try to compile and link a Fortran test program that:
     - Uses the `bigdft_run` module
     - Declares and calls: `bigdft_state(run, outs, info)`
   - If successful:
     - Defines `ax_have_BIGDFT=yes`
     - Sets `LIB_BIGDFT_CFLAGS`, `LIB_BIGDFT_LIBS`, `LIB_BIGDFT_DYNAMIC_LIBS`
   - If not found:
     - `ax_have_BIGDFT=no`
     - Configuration continues but without BigDFT support

---

## Output Variables

| Variable               | Description                                                              |
|-------------------------|--------------------------------------------------------------------------|
| `LIB_BIGDFT_CFLAGS`     | Include flags for BigDFT headers/modules                                 |
| `LIB_BIGDFT_LIBS`       | Linker flags for BigDFT and its dependencies                             |
| `LIB_BIGDFT_DYNAMIC_LIBS` | Libraries used during dynamic linkage detection                       |
| `ax_have_BIGDFT`        | Internal flag, "yes" if BigDFT is found, "no" otherwise                  |

---

## Notes

- This macro integrates a complete stack of scientific Fortran libraries, making it suitable for multiphysics or multiscale simulations.
- A successful test includes both module inclusion and calling a key subroutine, `bigdft_state`.
- The macro depends on several upstream libraries and will fail if any of them are missing.
- It does not stop configuration if BigDFT is not found (unlike AX_ATLAB).

