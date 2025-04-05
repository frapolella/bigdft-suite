# AX_ARCHIVE

**Defined in**: `archive.m4`  
**Macro Type**: `AC_DEFUN`

## Purpose

This macro checks for the presence of the `libarchive` library, which provides support for reading and writing archive formats (e.g., tar, zip). If found, it configures the appropriate compiler and linker flags.

---

## Behavior

### Supported Options

- `--with-archives[=yes|no]`  
  Enables or disables archive support (default is `yes`).
  
- `--with-archives-path=PATH`  
  Specifies a custom path to locate the libarchive installation.

---

## Detection Logic

1. If `--with-archives=no` is set:
   - Archive support is disabled.

2. If `--with-archives=yes` (default):
   - If `--with-archives-path` is provided:
     - Attempts to link against `libarchive` using:
       ```m4
       AC_CHECK_LIB([archive], [archive_read_data_block])
       ```
     - If successful:
       - Sets `LIB_ARCHIVE_CFLAGS` and `LIB_ARCHIVE_LIBS` accordingly.
   - Otherwise:
     - Uses `pkg-config`:
       ```m4
       PKG_CHECK_MODULES([LIB_ARCHIVE], [libarchive >= 2.4])
       ```

3. If `libarchive` is found:
   - Defines the preprocessor macro: `HAVE_LIB_ARCHIVE`
   - Sets the Automake conditional: `HAVE_LIB_ARCHIVE`

4. If not found:
   - Issues a warning: `libarchive is not available`

---

## Output Variables

| Variable             | Description                                 |
|----------------------|---------------------------------------------|
| `LIB_ARCHIVE_CFLAGS` | Include flags for libarchive                |
| `LIB_ARCHIVE_LIBS`   | Linker flags for libarchive                 |
| `ax_have_archive`    | Internal flag, set to `yes`, `no`, or `warn`|

---

## Notes

- Allows both pkg-config and manual path-based discovery.
- Can be integrated in builds that support optional archiving features.
- Cleanly defines conditional compilation and substitution variables.

---

## Example

In `configure.ac`:

```m4
AX_ARCHIVE
```

In `Makefile.am`:

```make
if HAVE_LIB_ARCHIVE
  AM_CPPFLAGS += $(LIB_ARCHIVE_CFLAGS)
  LDADD += $(LIB_ARCHIVE_LIBS)
endif
```
