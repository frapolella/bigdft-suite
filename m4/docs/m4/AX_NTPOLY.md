# AX_NTPOLY

**Defined in**: `ntpoly.m4`  
**Macro Type**: `AC_DEFUN`

## Purpose

This macro detects and configures support for the NTPOLY library (Numerical Tools for Polynomial Matrix Functions), specifically version 3 or greater. It uses AX_PACKAGE to validate Fortran compilation and linkage against NTPOLY and sets appropriate flags.

---

## Arguments

- `--disable-ntpoly`: Disable detection of NTPOLY support (default: enabled)
- `--with-NTPOLY-libs`: Override the default link flags for NTPOLY (e.g., `-lNTPoly`)
- `--with-NTPOLY-incs`: Override the include path (e.g., `-I/path/to/NTPOLY/include`)

---

## Behavior

1. By default, `ax_have_NTPOLY_search` is set to `"yes"`. This can be overridden via `--disable-ntpoly`.
2. Constructs default include paths using environment variable `C_INCLUDE_PATH`:
   - Appends `-I$path/NTPoly` for each path in `C_INCLUDE_PATH`.
3. Calls `AX_PACKAGE` to:
   - Require version: 3
   - Link with `-lNTPoly`
   - Use include paths generated from `C_INCLUDE_PATH`
   - Compile a test Fortran program that:
     - Uses `processgridmodule`
     - Calls `test_ntpoly_link()`
4. If successful:
   - Defines: `LIB_NTPOLY_CFLAGS`, `LIB_NTPOLY_LIBS`, `LIB_NTPOLY_DYNAMIC_LIBS`
   - Sets `ax_have_NTPOLY="yes"`
5. If disabled or not found:
   - Sets `ax_have_NTPOLY="no"`
   - No error is raised

---

## Output Variables

| Variable               | Description                                                        |
|--------------------------|--------------------------------------------------------------------|
| `LIB_NTPOLY_CFLAGS`      | Compiler flags to include NTPOLY headers                           |
| `LIB_NTPOLY_LIBS`        | Linker flags for NTPOLY                                            |
| `LIB_NTPOLY_DYNAMIC_LIBS`| Expected dynamic libraries (for static/dynamic distinction)        |
| `ax_have_NTPOLY`         | Internal status variable, "yes" if found, "no" otherwise           |

---

## Notes

- Uses a Fortran module test to validate `processgridmodule` and `test_ntpoly_link()`.
- Dynamically constructs include paths from the `C_INCLUDE_PATH` environment variable.
- Optional; configuration continues if NTPOLY is not found.
- No dependencies on other macros.
