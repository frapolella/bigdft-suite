# AX_FORTRAN_COMPILATION_SETUP

**Defined in**: `fortran.m4`  
**Macro Type**: `AC_DEFUN`

## Purpose

This macro sets up a full-featured Fortran compilation environment by combining multiple detection and configuration steps. It defines standard compiler flags, module naming conventions, OpenMP support, and installation paths.

---

## Behavior

1. Requires and runs:
   - `AC_PROG_FC`: detect the Fortran compiler
   - `AC_LANG(Fortran)`: set language for checks

2. Invokes the following macros in sequence:
   - `AC_FC_WRAPPERS()`: Fortran compiler wrappers (standard autoconf)
   - `AX_FC_DEFS()`: defines preprocessor compatibility macros
   - `AX_FC_OPENMP()`: tests and enables OpenMP flags
   - `AX_FC_RPATH()`: detects `-rpath` support
   - `AX_FC_TYPE_MISMATCH()`: manages mismatched argument types
   - `AX_COMPILER_INCLUDE_FLAGS()`: appends include flags from environment

3. Detects module naming convention:
   - `AX_FC_MOD()`
   - Sets Automake conditional: `CAPITALIZE` if module names are uppercase
   - Substitutes: `MODULE_EXT` with the `.mod` file extension used by the compiler

4. Sets the default module installation directory:
   - `AX_FC_MODULEDIR()`

5. Initializes compilation flags:
   - If `FFLAGS` is not set, initializes to `-O2`
   - If `FCFLAGS_f90` is set, appends it to `FCFLAGS`
   - If `FCFLAGS` is not set, initializes to `-O2`

---

## Output Variables

| Variable        | Description                                                     |
|------------------|-----------------------------------------------------------------|
| `FCFLAGS`, `FFLAGS` | Initialized or appended with `-O2` and `FCFLAGS_f90`          |
| `MODULE_EXT`     | File extension used for compiled Fortran modules (`mod`/`MOD`) |
| `moduledir`      | Installation directory for `.mod` files                        |
| `CAPITALIZE`     | Automake conditional: whether module names are capitalized     |

---

## Notes

- This macro consolidates the results of several Fortran capability checks into one call.
- It provides a robust setup for portable builds across multiple Fortran compilers.
- Typically used early in `configure.ac` to initialize Fortran-related paths and flags.

---

## Example

In `configure.ac`:
```m4
AX_FORTRAN_COMPILATION_SETUP
```

In `Makefile.am`:
```make
moduledir = $(includedir)
mod_DATA = mymod.$(MODULE_EXT)
```
