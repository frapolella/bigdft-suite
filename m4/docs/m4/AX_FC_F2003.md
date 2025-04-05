# AX_FC_F2003

**Defined in**: `fortran.m4`  
**Macro Type**: `AC_DEFUN`

## Purpose

This macro detects whether the Fortran compiler supports the Fortran 2003 intrinsic subroutine `get_command_argument()`. It enables conditional compilation of source code relying on this feature.

---

## Behavior

1. Pushes the Fortran language context.
2. Requires detection of the Fortran compiler via `AC_PROG_FC`.
3. Checks if the following code compiles:
   ```fortran
   program test
     character(len = 128) :: arg
     call get_command_argument(1, arg)
   end program test
   ```
4. If it compiles:
   - Sets: `ax_fc_get_command_argument=yes`
   - Defines: `HAVE_FC_GET_COMMAND_ARGUMENT`
   - Enables Automake conditional: `HAVE_FC_GET_COMMAND_ARGUMENT`
5. If not:
   - Sets: `ax_fc_get_command_argument=no`

6. Pops the Fortran language context.

---

## Output Variables

| Variable                      | Description                                                  |
|-------------------------------|--------------------------------------------------------------|
| `HAVE_FC_GET_COMMAND_ARGUMENT` | Preprocessor define and Automake conditional if supported    |

---

## Notes

- Useful to enable CLI argument parsing in portable Fortran projects.
- Silently disables feature if unavailable (no error raised).
- Can be used to control preprocessor macros or build options.

---

## Example

In `configure.ac`:
```m4
AX_FC_F2003
```

In your `Makefile.am`:
```make
if HAVE_FC_GET_COMMAND_ARGUMENT
  AM_CPPFLAGS += -DHAVE_FC_GET_COMMAND_ARGUMENT
endif
```
