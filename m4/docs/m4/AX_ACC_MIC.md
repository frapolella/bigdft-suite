# AX_ACC_MIC

**Defined in**: `acc.m4`  
**Macro Type**: `AC_DEFUN`

## Purpose

This macro enables conditional use of Intel MIC (Many Integrated Core) offloading support, typically for systems using Intel Xeon Phi coprocessors. It configures the build system to include the appropriate Intel compiler options required to generate MIC-compatible binaries.

---

## Arguments

- `--enable-mic`  
  Enables Intel MIC offloading support. Disabled by default.

---

## Behavior

1. Initializes:
   - `ax_have_acc_mic="no"` unless `--enable-mic` is passed.

2. If MIC support is enabled:
   - Appends the Intel-specific compiler flag `-mmic` to both:
     - `CFLAGS` — for C compilation
     - `FCFLAGS` — for Fortran compilation
   - This ensures all source files are compiled for the MIC target architecture.

---

## Output Variables

This macro directly modifies:
- `CFLAGS`
- `FCFLAGS`

by appending `-mmic` if the feature is enabled.

---

## Notes

- The macro assumes Intel's compiler toolchain is being used and that the host supports Intel MIC targets.
- It does not perform a runtime or compile-time check to verify if a MIC device is present or usable.
- Intel MIC is now deprecated and replaced by modern GPU offloading via DPC++ and oneAPI. However, this macro remains useful for legacy support.
