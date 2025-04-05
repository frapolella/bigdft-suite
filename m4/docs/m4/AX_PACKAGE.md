# AX_PACKAGE

**Defined in**: `suitepkg.m4`  
**Macro Type**: `AC_DEFUN`

## Purpose

`AX_PACKAGE` is a general-purpose detection macro used to configure external packages in Autotools-based builds. It handles:

- Compiler include flags
- Linker library flags
- Optional pkg-config support
- Test compilation/linkage
- Fallback to manual search if pkg-config is unavailable

It is used as the foundation for many project-specific macros (e.g., `AX_ATLAB`, `AX_CHESS`).

---

## Arguments

The macro accepts up to 10 positional arguments, typically passed from a project-specific macro:

1. `$1`: UPPERCASE package name (e.g., FOO)
2. `$2`: Minimum version required (e.g., `1.2`)
3. `$3`: Basic `-l` flags for dynamic linking (e.g., `-lfoo`)
4. `$4`: Additional `-l` flags for static linkage (e.g., `-lbar`)
5. `$5`: Default include flags (e.g., `-I/usr/include/foo`)
6. `$6`: Fortran (or C) test code to check module/header presence
7. `$7`: Code fragment for testing successful linkage
8. `$8`: Language (`Fortran` by default)
9. `$9`: pkg-config name (optional override, default = `lcv`)
10. `$10`: Additional headers or preamble for linkage test

---

## Behavior

1. Defines a lowercase version of the package name.
2. Accepts `--with-<pkg>-libs` and `--with-<pkg>-incs` from the user to override defaults.
3. First attempts to detect the package using `PKG_CHECK_MODULES`:
   - Uses version string from `$2`
   - Uses pkg-config name from `$9` or defaults to lowercase name
4. If found via pkg-config:
   - Sets `LIB_<pkg>_CFLAGS` and `LIB_<pkg>_LIBS`
5. If pkg-config fails:
   - Switches language context (`Fortran` or `$8`)
   - Tests module compilation using code from `$6`
   - If successful, tests linkage using code from `$7` and headers `$10`
   - First tries with `$3` (dynamic), then falls back to `$3 $4` (static)
6. If both tests pass:
   - Sets `LIB_<pkg>_CFLAGS`, `LIB_<pkg>_LIBS`, and `ax_have_<pkg>=yes`
7. Attempts to determine if linking is static or dynamic:
   - Compares actual linker flags to expected dynamic flags (`$3`)
8. Defines:
   - `LIB_<pkg>_DYNAMIC_LIBS` — Always set to `$3`
   - `ax_<pkg>_static` — Set to "yes" or "no"
9. Substitutes variables into `Makefile.in`

---

## Output Variables

| Variable                 | Description                                                 |
|--------------------------|-------------------------------------------------------------|
| `LIB_<pkg>_CFLAGS`       | Include flags for the package                               |
| `LIB_<pkg>_LIBS`         | Linker flags for the package                                |
| `LIB_<pkg>_DYNAMIC_LIBS` | Expected flags for dynamic linking                          |
| `ax_have_<pkg>`          | Internal variable set to "yes" if package is found          |
| `ax_<pkg>_static`        | "yes" if linked statically, "no" if linked dynamically      |

---

## Notes

- This macro supports both C and Fortran, controlled via `$8`.
- Fortran module compilation and linking are validated independently.
- Projects typically wrap this macro in project-specific macros (e.g., `AX_FOO`) to supply the arguments.
- It gracefully handles both pkg-config and manual flag specification, with thorough diagnostics.

