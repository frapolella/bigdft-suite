# AX_ATLAB

**Defined in**: `atlab.m4`  
**Macro Type**: `AC_DEFUN`

## Purpose

This macro tests for the presence of the ATLAB library (version 1.0 or greater), which is a component required for solving Poisson equations using multipole expansions in scientific simulations. It builds on the generic `AX_PACKAGE` macro and includes required dependencies.

---

## Arguments

This macro does not accept custom options directly. Instead, it uses default detection via `AX_PACKAGE` which allows:

- `--with-ATLAB-libs`: Manually specify link flags to `-latlab-1`
- `--with-ATLAB-incs`: Manually specify include path flags (e.g., `-I/path/to/atlab/include`)

---

## Behavior

1. Requires two dependent macros: `AX_FLIB` and `AX_LINALG`.
2. Invokes `AX_PACKAGE` to:
   - Search for the `ATLAB` library version ≥ 1.0.
   - Attempt to link using `-latlab-1` and `$LIB_FUTILE_LIBS $LINALG_LIBS`.
   - Use `$LIB_FUTILE_CFLAGS` to find Fortran modules.
   - Test compilation of a Fortran snippet using `f_multipoles`.
   - Test for presence of the runtime function `ISF_family()`.
3. If the package is found:
   - Sets the variables `LIB_ATLAB_CFLAGS`, `LIB_ATLAB_LIBS`, and `LIB_ATLAB_DYNAMIC_LIBS`.
   - Defines `ax_have_ATLAB=yes`.
4. If the library is not found:
   - Fails configuration with an error message:  
     `"Atlab library not found, cannot proceed."`

---

## Output Variables

| Variable            | Description                                                        |
|---------------------|--------------------------------------------------------------------|
| `LIB_ATLAB_CFLAGS`  | Include flags used to compile code with ATLAB headers              |
| `LIB_ATLAB_LIBS`    | Linker flags to link against the ATLAB library and dependencies    |
| `LIB_ATLAB_DYNAMIC_LIBS` | Dynamically-detected libraries (used to verify linkage mode) |
| `ax_have_ATLAB`     | Internal status variable indicating whether ATLAB was found        |

---

## Notes

- This macro is designed to fail hard if ATLAB is not found, reflecting its critical role.
- All detection logic is delegated to the reusable `AX_PACKAGE` macro.
- This macro is often included in scientific codes relying on the Poisson Solver framework.

