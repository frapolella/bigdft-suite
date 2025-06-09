# AX_OPENBABEL

**Defined in**: `babel.m4`  
**Macro Type**: `AC_DEFUN`

## Purpose

This macro optionally detects and enables support for the OpenBabel chemistry library (version 2.0 or higher). It uses the AX_PACKAGE infrastructure to validate compiler and linker compatibility with OpenBabel.

---

## Arguments

- `--enable-openbabel`  
  Enables or disables the OpenBabel detection.  
  Default: enabled.

If enabled, AX_PACKAGE supports:
- `--with-OPENBABEL-libs` – Specify library path and flags (e.g., `-L/path -lopenbabel`)
- `--with-OPENBABEL-incs` – Specify include directory (e.g., `-I/path/to/openbabel`)

---

## Behavior

1. Initializes internal variable `ax_have_OPENBABEL_search="yes"` by default.
2. Reads `--enable-openbabel` to override the default if explicitly set to "no".
3. If OpenBabel search is enabled:
   - Calls `AX_PACKAGE` to:
     - Require OpenBabel version ≥ 2.0
     - Look for `-lopenbabel` using pkg-config (if possible)
     - Try to compile a small C++ program that includes:
       ```cpp
       #include <openbabel/obconversion.h>
       OpenBabel::OBConversion conv;
       ```
     - Link against the library using a small main function that opens a file stream.
4. If the tests pass:
   - Sets `ax_have_OPENBABEL="yes"`
   - Defines variables `LIB_OPENBABEL_CFLAGS`, `LIB_OPENBABEL_LIBS`, and `LIB_OPENBABEL_DYNAMIC_LIBS`
   - Defines Automake conditional: `HAVE_OPENBABEL`
5. If disabled or not found:
   - Sets `ax_have_OPENBABEL="no"`
   - Automake conditional is not activated

---

## Output Variables

| Variable                | Description                                                           |
|--------------------------|-----------------------------------------------------------------------|
| `LIB_OPENBABEL_CFLAGS`   | Compiler flags to use OpenBabel headers                              |
| `LIB_OPENBABEL_LIBS`     | Linker flags to use the OpenBabel library                            |
| `LIB_OPENBABEL_DYNAMIC_LIBS` | List of dynamic libraries used, for comparing static/dynamic use |
| `ax_have_OPENBABEL`      | Internal variable indicating presence of OpenBabel                   |
| `HAVE_OPENBABEL`         | Automake conditional enabled if OpenBabel is found                   |

---

## Notes

- This macro is C++ specific and includes header `<openbabel/obconversion.h>`.
- It performs a simple file-based construction of an `OBConversion` object to test linkage.
- Failure to detect the library will not terminate configuration.
