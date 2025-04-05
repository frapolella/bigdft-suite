# AX_ACC_CUDA

**Defined in**: `acc.m4`  
**Macro Type**: `AC_DEFUN`

## Purpose

This macro provides support for enabling GPU computing via NVIDIA CUDA libraries in the build system. It conditionally configures compilation and linking flags to use CUDA components such as cuBLAS, cuFFT, and the CUDA runtime.

It is typically used in scientific or high-performance computing packages to optionally accelerate computations using NVIDIA GPUs.

---

## Arguments

- `--enable-cuda-gpu`  
  Enables the CUDA-based GPU backend. Disabled by default.

- `--with-cuda-path=PATH`  
  Optional path to the CUDA toolkit installation (default: `/usr/local/cuda`). Used to locate CUDA headers and libraries.

- `--with-cuda-libs="LIBS"`  
  Optional link flags for CUDA libraries. Defaults to `-lcudart -lcublas -lcufft`.

---

## Behavior

1. Defines and initializes a flag:  
   - `ax_have_acc_cuda="no"`  
   - Set to `"yes"` only if `--enable-cuda-gpu` is explicitly provided.

2. If enabled:
   - Reads optional `--with-cuda-path` and `--with-cuda-libs`.
   - Sets CUDA_PATH and uses it to form include path and library locations.
   - Uses `AC_LANG_PUSH(C)` to check for the presence of the `cublas.h` header file in the expected include directory.
   - Issues warnings if headers are missing.

3. Outputs:
   - AC_SUBSTs the variable `CUDA_PATH` to be used in Makefiles.
   - Emits messages with `AC_MSG_CHECKING` and `AC_MSG_RESULT` for debugging the configuration step.

---

## Output Variables

| Variable     | Description                                    |
|--------------|------------------------------------------------|
| `CUDA_PATH`  | The root path to the CUDA installation, from `--with-cuda-path` or default `/usr/local/cuda` |

---

## Notes

- This macro assumes a standard CUDA installation structure: `include/` for headers and `lib64/` or `lib/` for libraries.
- It does not automatically detect if a system has a CUDA-capable GPU. It only configures the build environment.
- Compilation checks for `cublas.h` ensure minimal validation of a working CUDA SDK.
