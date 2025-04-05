# AX_FC_OPENMP

**Defined in**: `fortran.m4`  
**Macro Type**: `AC_DEFUN`

## Purpose

This macro detects whether the Fortran compiler supports OpenMP, and if so, determines the correct compiler flag to enable it. It also supports user-specified OpenMP flags.

---

## Behavior

1. Pushes the Fortran language context.
2. Requires `AC_PROG_FC` to ensure a Fortran compiler is available.
3. Accepts a `--with-openmp` option to allow users to specify an OpenMP flag:
   ```sh
   ./configure --with-openmp="-fopenmp"
   ```

4. If `--with-openmp` is set to `auto` (default):
   - Tries the following flags in order:
     - `-fopenmp`
     - `-qsmp=omp`
     - `-openmp`

5. For each flag:
   - Compiles a simple hello-world Fortran program to ensure the flag is accepted
   - Then attempts to compile a test program with a fake OpenMP directive (`!$omp CHOKE_ME`)
   - If compilation fails on the fake directive, it assumes OpenMP was correctly parsed

6. If OpenMP is detected:
   - Sets: `FCFLAGS_OPENMP = <flag>`
   - Substitutes the variable with `AC_SUBST`
7. If no working flag is found:
   - Sets: `FCFLAGS_OPENMP` to an empty string
   - Warns the user if a bad flag was explicitly given

8. Pops the Fortran language context

---

## Output Variables

| Variable            | Description                                      |
|---------------------|--------------------------------------------------|
| `FCFLAGS_OPENMP`    | Compiler flag needed to enable OpenMP support    |

---

## Notes

- Automatically detects flags for multiple compiler families (GNU, IBM, Intel).
- Rejects compilers that claim to support OpenMP but do not parse directives.
- Useful to conditionally compile parallel sections of code.

---

## Example

In `configure.ac`:
```m4
AX_FC_OPENMP
```

In `Makefile.am`:
```make
my_prog_FCFLAGS = $(FCFLAGS_OPENMP)
```
