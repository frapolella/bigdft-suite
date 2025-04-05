# AX_PSOLVER

**Defined in**: `psolver.m4`  
**Macro Type**: `AC_DEFUN`

## Purpose

This macro detects and enables support for the Poisson Solver (PSolver) library used in electronic structure codes. It checks for the availability of the required modules and linker flags, validates correct compilation and linkage, and integrates PSolver with MPI and ATLAB.

---

## Arguments

AX_PSOLVER uses the `AX_PACKAGE` interface, which supports:

- `--with-PSOLVER-libs`: Specify custom link flags for the PSolver library (e.g., `-lPSolver-1`)
- `--with-PSOLVER-incs`: Provide include/module flags for the PSolver headers
- `--with-psolver`: General enable/disable switch (default: enabled)

---

## Behavior

1. Requires:
   - `AX_ATLAB`, which in turn depends on `AX_FLIB`, `AX_LINALG`, and `AX_MPI`
   - Ensures dependencies like `LIB_ATLAB_LIBS` and `LIB_ATLAB_CFLAGS` are already set

2. Uses `AX_PACKAGE` with:
   - Version ≥ 1.9
   - Library: `-lPSolver-1`
   - Extra dependencies: `$LIB_ATLAB_LIBS`
   - Include flags: `$LIB_ATLAB_CFLAGS`
   - Compilation test program that uses:
     - Modules: `psbase`, `psbox`, `poisson_solver`
     - Writes version using `PS_getVersion()`
   - Linkage test includes:
     - `use Poisson_solver`
     - Declares and calls: `H_Potential("G", ...)`

3. If both tests pass:
   - Defines `LIB_PSOLVER_LIBS`, `LIB_PSOLVER_CFLAGS`
   - Sets `ax_have_PSOLVER="yes"`

4. If detection fails:
   - No fatal error is triggered (PSolver is optional)
   - Variables are not substituted

5. Deprecated internal logic (commented out):
   - Includes fallback compilation/linkage tests
   - Additional substitution logic for pkg-config

---

## Output Variables

| Variable              | Description                                                       |
|------------------------|-------------------------------------------------------------------|
| `LIB_PSOLVER_LIBS`     | Linker flags for the PSolver library and its dependencies         |
| `LIB_PSOLVER_CFLAGS`   | Include flags for Fortran modules of PSolver                      |
| `ax_have_PSOLVER`      | Internal status variable: "yes" if found, else not defined        |

---

## Notes

- This macro delegates most logic to `AX_PACKAGE`, and requires ATLAB to already be configured.
- The test ensures both compilation (use of modules) and linkage (symbol resolution).
- It is common in electronic structure software relying on Poisson solvers in periodic or confined systems.
