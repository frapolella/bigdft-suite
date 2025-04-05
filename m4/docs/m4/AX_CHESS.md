# AX_CHESS

**Defined in**: `chess.m4`  
**Macro Type**: `AC_DEFUN`

## Purpose

This macro checks for the presence of the CHESS (Chebyshev Sparse Solver) library version 0.1.3 or greater. It enables automatic integration of CHESS's Fortran modules for sparse matrix operations into scientific codebases. It uses the generic AX_PACKAGE infrastructure for detection and configuration.

---

## Arguments

AX_CHESS uses the AX_PACKAGE framework, which provides:

- `--with-CHESS-libs`: Specify the path and link flags for `-lCheSS-1` manually.
- `--with-CHESS-incs`: Specify include flags if Fortran module paths are not standard.

---

## Behavior

1. Declares dependencies on:
   - `AX_ATLAB` and indirectly on `AX_MPI`, `AX_LINALG`, `AX_FLIB`.
2. Calls `AX_PACKAGE` with:
   - Required version: `0.1.3`
   - Linker flag: `-lCheSS-1`
   - Dependencies: `$LIB_ATLAB_LIBS` (output from AX_ATLAB)
   - Include flags: `$LIB_ATLAB_CFLAGS`
   - Fortran test program that:
     - Uses modules `sparsematrix_base` and `sparsematrix_highlevel`
     - Declares `sparse_matrix` and `matrices` types
     - Calls `matrices_init(...)`
3. If the test succeeds:
   - Sets `ax_have_CHESS="yes"`
   - Defines output variables:
     - `LIB_CHESS_CFLAGS`, `LIB_CHESS_LIBS`, `LIB_CHESS_DYNAMIC_LIBS`
   - Defines Automake conditional: `HAVE_CHESS`
4. If not found:
   - Sets `ax_have_CHESS="no"`
   - Does not stop configuration — CHESS is optional

---

## Output Variables

| Variable              | Description                                                     |
|------------------------|-----------------------------------------------------------------|
| `LIB_CHESS_CFLAGS`     | Compiler flags to use CHESS modules                             |
| `LIB_CHESS_LIBS`       | Linker flags to link CHESS and dependencies                     |
| `LIB_CHESS_DYNAMIC_LIBS` | Libraries used during dynamic linking test                   |
| `ax_have_CHESS`        | Internal status variable ("yes" or "no")                        |
| `HAVE_CHESS`           | Automake conditional, active if CHESS was successfully found    |

---

## Notes

- CHESS provides a sparse matrix interface designed for high-performance solvers based on Chebyshev filtering.
- The macro relies on AX_ATLAB to resolve upstream dependencies.
- The test ensures that core CHESS modules are both accessible and linkable.
- It is non-fatal: absence of CHESS disables related features but does not interrupt the build.
