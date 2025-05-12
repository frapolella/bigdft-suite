# AX_PSPIO

**Defined in**: `pspio.m4`  
**Macro Type**: `AC_DEFUN`

## Purpose

This macro detects and configures support for the PSPIO (Pseudopotential I/O) library. It ensures that the Fortran modules and linker flags for PSPIO are correctly detected, using the AX_PACKAGE framework.

---

## Arguments

As a wrapper around `AX_PACKAGE`, it supports:

- `--with-PSPIO-libs`: Provide PSPIO library flags manually (e.g., `-lpspiof -lpspio`)
- `--with-PSPIO-incs`: Provide PSPIO include/module paths

---

## Behavior

1. Requires:
   - `AX_LINALG` (to set `$LINALG_LIBS` as a dependency)
2. Calls `AX_PACKAGE` to:
   - Require version: 0.2.0
   - Link with: `-lpspiof -lpspio` and additional: `-lgsl $LINALG_LIBS`
   - Use default include flags (empty in this case)
   - Compile a Fortran test program using the `pspiof_m` module
     - Prints the value of `PSPIO_SUCCESS`
   - Link against a function call:
     - `pspiof_pspdata_alloc(pspio)` with a `pspiof_pspdata_t` object
3. If successful:
   - Sets: `LIB_PSPIO_CFLAGS`, `LIB_PSPIO_LIBS`, `LIB_PSPIO_DYNAMIC_LIBS`
   - Sets: `ax_have_PSPIO="yes"`
4. If PSPIO is not found:
   - AX_PACKAGE handles fallback and error messages

---

## Output Variables

| Variable               | Description                                                         |
|--------------------------|---------------------------------------------------------------------|
| `LIB_PSPIO_CFLAGS`       | Include/module flags for PSPIO                                      |
| `LIB_PSPIO_LIBS`         | Linker flags for PSPIO and its dependencies                         |
| `LIB_PSPIO_DYNAMIC_LIBS` | Expected dynamic libraries                                          |
| `ax_have_PSPIO`          | Internal status flag, set to "yes" if PSPIO was found              |

---

## Notes

- Depends on GSL (`-lgsl`) and linear algebra libraries (`$LINALG_LIBS`).
- Performs both compile-time and link-time tests with Fortran modules.
- No fatal error is raised if PSPIO is not found — fallback behavior is handled by AX_PACKAGE.
