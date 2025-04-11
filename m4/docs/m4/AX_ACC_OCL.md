# AX_ACC_OCL

**Defined in**: `acc.m4`  
**Macro Type**: `AC_DEFUN`

## Purpose

This macro configures support for GPU acceleration via the OpenCL framework. It checks for necessary headers and libraries, and provides build system variables to compile and link OpenCL-based implementations.

---

## Arguments

- `--enable-opencl`  
  Enables the OpenCL backend (disabled by default).

- `--with-ocl-path=PATH`  
  Optional root path to an OpenCL installation (default is `/usr`). This is used to locate headers and libraries manually.

---

## Behavior

1. Initializes a variable:  
   - `ax_have_acc_ocl="no"` by default  
   - Set to `"yes"` only if `--enable-opencl` is passed.

2. If OpenCL is enabled:
   - Uses AC_LANG_PUSH(C) to set the language to C for header/library checks.
   - Checks for the presence of the header file CL/cl.h (under `include/`).
   - If the header is missing, it disables OpenCL and emits a warning.

3. If the header is found:
   - Prepares the variables:
     - `OCL_INCLUDE_PATH` → path to OpenCL headers
     - `OCL_INCLUDE` → include flag for compiler
   - Substitutes those for use in Makefiles.
   - Tries linking with `-lOpenCL`, optionally using `-L<path>/lib` if a path was provided.
   - If linking fails, it disables OpenCL and emits a warning.

---

## Output Variables

| Variable          | Description                                 |
|-------------------|---------------------------------------------|
| `OCL_INCLUDE_PATH`| Full path to OpenCL headers (e.g. /usr/include) |
| `OCL_INCLUDE`     | Compiler flags to include OpenCL headers (e.g. `-I/usr/include`) |

Note: No explicit `LIBS` substitution is done, but the macro checks for linkability of `-lOpenCL`.

---

## Notes

- This macro performs robust validation by checking both headers and linkability.
- It does not auto-discover OpenCL paths — user must provide them via `--with-ocl-path` if not in system defaults.
- Compatible with various OpenCL implementations (e.g., Intel, AMD, NVIDIA).

