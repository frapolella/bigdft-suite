# AX_ARCHIVE

**Defined in**: `archive.m4`  
**Macro Type**: `AC_DEFUN`

## Purpose

This macro adds optional support for output file archiving using libarchive. It checks for the availability of the libarchive development libraries and headers either via pkg-config or a user-specified path, and sets the necessary compiler and linker flags accordingly.

---

## Arguments

- `--with-archives`  
  Enables support for archive file output. Default is enabled.

- `--with-archives-path=PATH`  
  Specifies a manual path to search for the libarchive library (default is system path).

---

## Behavior

1. Checks whether archive support is requested via `--with-archives` (default is "yes").
2. If enabled:
   - If no path is provided:
     - Uses `PKG_CHECK_MODULES` to locate `libarchive >= 2.4`.
   - If a path is provided:
     - Temporarily modifies `LDFLAGS` to include the path and uses `AC_CHECK_LIB` to search for the `archive_read_data_block` symbol.
     - If successful, sets:
       - `LIB_ARCHIVE_CFLAGS` to include the headers
       - `LIB_ARCHIVE_LIBS` to link against the library
   - If the library is found:
     - Defines `HAVE_LIB_ARCHIVE`
     - Enables Automake conditional `HAVE_LIB_ARCHIVE`
   - If not found:
     - Issues a warning but continues configuration.

---

## Output Variables

| Variable              | Description                                          |
|------------------------|------------------------------------------------------|
| `LIB_ARCHIVE_CFLAGS`   | Compiler flags to include libarchive headers         |
| `LIB_ARCHIVE_LIBS`     | Linker flags to link against libarchive              |
| `HAVE_LIB_ARCHIVE`     | Automake conditional set if libarchive is available  |

---

## Notes

- The macro supports both pkg-config and manual detection paths.
- If libarchive is not found, the macro does not fail but instead issues a warning.
- Useful for applications needing optional archive file support for output or packaging.
