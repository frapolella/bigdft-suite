# AX_LINALG

**Defined in**: `linalg.m4`  
**Macro Type**: `AC_DEFUN`

## Purpose

This macro detects and configures support for basic and advanced linear algebra libraries in Fortran projects. It provides flexibility to:

- Use custom LAPACK/BLAS replacements via `--with-ext-linalg`
- Fall back to standard system LAPACK and BLAS
- Detect and enable MPI-parallel libraries (BLACS and SCALAPACK)

---

## Arguments

- `--with-ext-linalg` – Provide custom LAPACK/BLAS replacement libraries (e.g., `-lopenblas`)
- `--with-ext-linalg-path` – Directory for custom libraries
- `--with-blas` – Enable detection of system BLAS (default: yes)
- `--with-blas-path` – Directory to find BLAS
- `--with-lapack` – Enable detection of system LAPACK (default: yes)
- `--with-lapack-path` – Directory to find LAPACK
- `--with-blacs` – Enable BLACS (default: `-lblacs`)
- `--with-blacs-path` – Directory to find BLACS libraries
- `--with-scalapack` – Enable SCALAPACK (default: `-lscalapack`)
- `--with-scalapack-path` – Directory to find SCALAPACK libraries

---

## Behavior

1. Requires `AX_MPI` (Fortran MPI setup).
2. Checks for user-specified external linear algebra library (`--with-ext-linalg`).
   - Tries to link with `dsysv` symbol.
   - Sets `LINALG_LIBS` to the user-specified value if successful.
   - Also tries to detect SCALAPACK support via `pdsygvx` and `blacs_get`.

3. If no external library is given:
   - Detects system BLAS and LAPACK separately using `AC_CHECK_LIB`.
   - Uses symbols `dcopy` and `dsysv` for validation.
   - Appends to `LINALG_LIBS`.

4. If MPI is enabled:
   - Searches for BLACS:
     - Tries a variety of common names and link combinations.
     - Uses `blacs_get` symbol to validate.
   - Searches for SCALAPACK:
     - Tries `pdsygvx` symbol.
     - Appends libraries to `LINALG_LIBS` if found.

5. Sets Automake conditional `USE_BLACS` if SCALAPACK is found.

---

## Output Variables

| Variable        | Description                                           |
|------------------|-------------------------------------------------------|
| `LINALG_LIBS`    | Final list of linker flags for all linear algebra libs |

## Automake Conditionals

| Conditional     | Activated When                          |
|------------------|------------------------------------------|
| `USE_BLACS`      | SCALAPACK is found and usable            |

---

## Notes

- This macro offers maximum flexibility for scientific builds: custom libs, vendor libs, or standard ones.
- Detection is based on successful linking of key routines (`dsysv`, `dcopy`, `pdsygvx`, `blacs_get`).
- BLACS and SCALAPACK detection is MPI-dependent.
- Ensures all linker flags are tested and validated.

