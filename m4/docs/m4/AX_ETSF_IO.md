# AX_ETSF_IO

**Defined in**: `etsfio.m4`  
**Macro Type**: `AC_DEFUN`

## Purpose

This macro detects and configures support for the ETSF_IO Fortran library, used for reading and writing standardized scientific data formats. It checks for both the ETSF_IO and NetCDF libraries and sets the appropriate compiler and linker flags if they are available.

---

## Arguments

- `--with-etsf-io`: Enable support for ETSF_IO (default: no)
- `--with-etsf-io-path=PATH`: Specify the installation path of ETSF_IO (default: /usr)
- `--with-netcdf-path=PATH`: Specify the NetCDF installation path (default: /usr)
- `--with-netcdf-libs=LIBS`: Specify the NetCDF link flags (default: `-lnetcdff -lnetcdf`)

---

## Behavior

1. Initializes `ax_have_etsf_io="no"`.
2. If `--with-etsf-io=yes` is specified:
   - Sets `LDFLAGS` and `FCFLAGS` based on:
     - `--with-etsf-io-path`
     - `--with-netcdf-path` (if provided and different from ETSF_IO path)
   - Appends `-letsf_io` and NetCDF libraries to `LIBS`.
3. Tries to compile a test Fortran program using:
   - `use etsf_io`
   - Subroutine: `etsf_io_data_init(...)`
4. If the test succeeds:
   - Sets `ax_have_etsf_io="yes"`
   - Defines:
     - `LIBETSFIO_INCLUDE`: include flags for ETSF_IO and NetCDF headers
     - `LIBETSFIO_LIBS`: `-letsf_io_utils -letsf_io` and NetCDF libraries
   - Enables Automake conditional `HAVE_ETSF_IO`
5. If the test fails:
   - Sets `ax_have_etsf_io="warn"` and does not halt configuration
6. Restores original compiler/linker flags after testing

---

## Output Variables

| Variable              | Description                                                   |
|------------------------|---------------------------------------------------------------|
| `LIBETSFIO_INCLUDE`    | Flags to include ETSF_IO and NetCDF headers in compilation    |
| `LIBETSFIO_LIBS`       | Linker flags for ETSF_IO and NetCDF libraries                 |
| `ax_have_etsf_io`      | Internal status variable ("yes", "no", or "warn")             |
| `HAVE_ETSF_IO`         | Automake conditional active if ETSF_IO support is detected    |

---

## Notes

- ETSF_IO requires NetCDF, and this macro allows specifying paths and link flags for both.
- If detection fails, configuration issues a warning but does not abort.
- The test ensures the `etsf_io_data_init` routine is usable at compile and link time.
- Ideal for scientific applications needing standard-compliant I/O formats.
