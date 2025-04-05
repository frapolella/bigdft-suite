# AX_FLIB

**Defined in**: `flib.m4`  
**Macro Type**: `AC_DEFUN`

## Purpose

This macro configures support for the FUTILE (Fortran Utility Library) and LIBDICTS libraries. These libraries provide foundational utilities such as memory handling, YAML parsing, and dictionary-based key-value access for scientific software. This macro is critical for many Fortran applications and fails if FUTILE is not found.

---

## Arguments

This macro uses the `AX_PACKAGE` interface, allowing:

- `--with-FUTILE-libs`: Specify library path and flags, e.g. `-L/path -lfutile-1`
- `--with-FUTILE-incs`: Specify include/module paths
- `--with-LIBDICTS-libs`: Optional; specify dictionary library link flags

---

## Behavior

1. Declares dependencies:
   - `AX_LINALG` (for linear algebra dependencies)
   - `AM_PATH_PYTHON` (for locating Python integration)

2. Invokes `AX_PACKAGE` to detect `FUTILE`:
   - Required version: 1.9
   - Link flags: `-lfutile-1` with optional `-lyaml -lrt $LINALG_LIBS`
   - Fortran test program includes:
     - `use yaml_parse`, `use yaml_output`, `use dynamic_memory`, `use wrapper_linalg`
     - Tests dictionary functionality and BLAS-level call: `axpy(...)`
     - Runtime call: `f_lib_initialize()`
   - If the first call fails, it retries detection without `-lrt`.

3. If FUTILE is not found, configuration fails:
   ```sh
   AC_MSG_ERROR([Futile library not found, cannot proceed.])
   ```

4. Probes installation of Python interface to FUTILE:
   - Initializes `FUTILE_PYTHONDIR` to a default location
   - Uses `pkg-config` to override if available
   - Substitutes this variable into the Makefiles

5. Optionally detects `LIBDICTS`:
   - Required version: 1.8
   - Linker flag: `-ldicts`
   - Test program:
     - Uses the `dictionaries` module
     - Initializes a dictionary object
     - Tests compatibility with `f_loc` and `f_address` intrinsics

---

## Output Variables

| Variable              | Description                                                        |
|------------------------|--------------------------------------------------------------------|
| `LIB_FUTILE_LIBS`      | Linker flags to use the FUTILE library                             |
| `LIB_FUTILE_CFLAGS`    | Include/module flags for FUTILE headers                            |
| `LIBDICTS_LIBS`        | Linker flags for the optional LIBDICTS library                     |
| `LIBDICTS_CFLAGS`      | Include/module flags for LIBDICTS                                  |
| `FUTILE_PYTHONDIR`     | Path to the Python bindings directory of FUTILE                    |

---

## Notes

- FUTILE is required, and failure to detect it will halt configuration.
- LIBDICTS is an optional enhancement; its presence is tested but not required.
- The macro is compatible with pkg-config for Python installation paths.
- It ensures that the detected libraries are usable at both compile and link time using realistic test programs.
