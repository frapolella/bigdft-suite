# AX_FC_DEFS

**Defined in**: `defs.m4`  
**Macro Type**: `AC_DEFUN`

## Purpose

This macro detects the correct syntax for defining preprocessor flags in Fortran compilers. Different compilers use different conventions (e.g., `-D`, `-WF,-D`) to pass `#define` macros to the preprocessor. This macro identifies which form works and stores it for consistent use in your build system.

---

## Behavior

1. Switches to the Fortran language (`AC_LANG_PUSH(Fortran)`).
2. Requires a working Fortran compiler via `AC_PROG_FC`.
3. Creates a temporary Fortran source file `defstest.F90` that uses a preprocessor conditional:
   ```fortran
   #if defined TEST_FLAG
   ! choke me
   #else
   choke me
   #endif

   program test_defs
     write(*,*) "yes"
   end program test_defs
   ```

4. Tries to compile it with:
   - `-DTEST_FLAG`
   - If successful, sets `ax_fc_defs=""`
5. If the above fails, retries with:
   - `-WF,-DTEST_FLAG` (used by xlf or Fujitsu compilers)
   - If successful, sets `ax_fc_defs="-WF,"`
6. If neither works, `ax_fc_defs="unknown"`
7. Deletes the temporary test file
8. Defines the `FCDEFS` variable with the detected prefix
9. Pops the Fortran language context

---

## Output Variables

| Variable   | Description                                             |
|------------|---------------------------------------------------------|
| `FCDEFS`   | Set to the correct prefix (e.g. `""` or `-WF,`) for use with `-D` |

---

## Notes

- This macro helps ensure that `-DNAME=VALUE` flags can be reliably passed in `Makefile.am` to Fortran compilers.
- Compilers like gfortran, Intel ifort support `-D`, while others like xlf need `-WF,-D`.

---

## Example

In your `configure.ac`:
```m4
AX_FC_DEFS
```

In your `Makefile.am`:
```make
AM_FCFLAGS = $(FCDEFS)-DMYFLAG
```

This ensures compatibility across Fortran compilers.
