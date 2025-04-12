# AX_SIRIUS

**Defined in**: `sirius.m4`  
**Macro Type**: `AC_DEFUN`

## Purpose

This macro detects and configures support for the SIRIUS library (version 6.5 or higher), a scientific simulation engine written in C++ with a Fortran interface. It uses AX_PACKAGE to check that SIRIUS can be used from Fortran and sets up compiler/linker flags.

---

## Arguments

- `--enable-sirius`: Enable detection of SIRIUS (default: yes)
- `--with-SIRIUS-libs`: Specify SIRIUS library flags (e.g., `-lsirius`)
- `--with-SIRIUS-incs`: Specify include paths (defaults derived from `C_INCLUDE_PATH`)

---

## Behavior

1. Initializes detection flag `ax_have_SIRIUS_search="yes"` (can be disabled with `--disable-sirius`)
2. If enabled:
   - Constructs a list of include paths using `C_INCLUDE_PATH` by appending `/sirius`
   - Calls `AX_PACKAGE` with:
     - Minimum version: 6.5
     - Linker flag: `-lsirius`
     - Include paths: derived from `C_INCLUDE_PATH`
     - Fortran test program:
       - Uses `iso_c_binding` and `sirius`
       - Calls `sirius_initialize(withMPI)` with `withMPI` as a `logical(c_bool)`
3. If successful:
   - Sets `ax_have_SIRIUS="yes"`
   - Defines `LIB_SIRIUS_LIBS`, `LIB_SIRIUS_CFLAGS`, `LIB_SIRIUS_DYNAMIC_LIBS`
4. If not found or disabled:
   - Sets `ax_have_SIRIUS="no"`

---

## Output Variables

| Variable               | Description                                                          |
|--------------------------|----------------------------------------------------------------------|
| `LIB_SIRIUS_CFLAGS`      | Include flags for using the SIRIUS module                            |
| `LIB_SIRIUS_LIBS`        | Linker flags for the SIRIUS library                                  |
| `LIB_SIRIUS_DYNAMIC_LIBS`| Expected dynamic libraries                                           |
| `ax_have_SIRIUS`         | Internal status variable: "yes" if SIRIUS was found, else "no"       |

---

## Notes

- Detection is based on successful Fortran module use and linking with `sirius_initialize`.
- Uses `iso_c_binding` and C boolean type for interoperability.
- Include flags are derived automatically from `C_INCLUDE_PATH`, assuming a `sirius` subdirectory.
- Optional — no fatal error occurs if SIRIUS is not found.
