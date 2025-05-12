# AX_FC_RPATH

**Defined in**: `dynlib.m4`  
**Macro Type**: `AC_DEFUN`

## Purpose

This macro detects the correct compiler flag to pass an `rpath` (runtime library path) to the Fortran compiler linker. It ensures binaries can locate shared libraries at runtime without requiring `LD_LIBRARY_PATH`.

---

## Behavior

1. Requires:
   - `AX_FLAG_PIC`, which defines linker wrapper variables like `ax_fc_linker_wl` and `ax_fc_linker_rpath`
2. Switches to Fortran language via `AC_LANG_PUSH(Fortran)`
3. Defines a helper shell function `f90_test_rpath()`:
   - Temporarily modifies `LDFLAGS` by appending `${ax_fc_linker_wl}${ax_fc_linker_rpath}$PWD`
   - Attempts to compile a test program:
     ```fortran
     program test
       write(*,*) "test"
     end program test
     ```
   - If successful, sets `ax_fc_rpath = "${ax_fc_linker_wl}${ax_fc_linker_rpath}"`
   - Otherwise, sets `ax_fc_rpath = "no"`
4. Displays the test result with `AC_MSG_RESULT`
5. If a valid flag was found:
   - Substitutes it via `AC_SUBST([FC_RPATH], [$ax_fc_rpath])`
6. If not, issues a warning

---

## Output Variables

| Variable    | Description                                                    |
|-------------|----------------------------------------------------------------|
| `FC_RPATH`  | Valid linker flag for encoding rpath for the Fortran compiler  |

---

## Notes

- Often used when building shared libraries to embed the location of dependencies.
- Relies on lower-level information from `AX_FLAG_PIC` for platform-specific linker wrappers.
- This macro does not fail if rpath support is missing — it silently disables `FC_RPATH`.

---

## Example

In `configure.ac`:
```m4
AX_FLAG_PIC
AX_FC_RPATH
```

In your `Makefile.am`:
```make
my_program_LDFLAGS = $(FC_RPATH)
```
