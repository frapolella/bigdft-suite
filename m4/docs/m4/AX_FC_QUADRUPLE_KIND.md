# AX_FC_QUADRUPLE_KIND

**Defined in**: `ax_fc_quadruple_kind.m4`  
**Macro Type**: `AC_DEFUN`

## Purpose

This macro checks whether the Fortran compiler supports quadruple precision, as indicated by a non-negative result from:

```fortran
selected_real_kind(33, 4931)
```

This corresponds to ≥33 decimal digits of precision and a very large exponent range (≈16 bytes per value). If supported, it defines relevant flags for use in conditional compilation or module definitions.

---

## Behavior

1. **Requires**:
   - A working Fortran compiler via `AC_PROG_FC`
2. **Switches to Fortran language mode**

3. **Compiles the following test**:
   ```fortran
   program test_quad
     implicit none
     integer, parameter :: f_quadruple = selected_real_kind(33, 4931)
     real(f_quadruple) :: x
     x = 1.0_f_quadruple
     print *, x
   end program test_quad
   ```

   - If `f_quadruple < 0`, the compiler will emit an error (invalid kind selector).
   - If compilation succeeds, quadruple precision is assumed to be supported.

4. **If successful**:
   - Defines the C macro: `HAVE_QUADRUPLE_KIND`
   - Sets shell variable: `ax_fc_quadruple_kind = yes`
   - Sets Automake conditional: `HAVE_QUADRUPLE_KIND`

5. **If unsupported**:
   - Sets: `ax_fc_quadruple_kind = no`

---

## Output Variables

| Variable               | Description                                                      |
|------------------------|------------------------------------------------------------------|
| `HAVE_QUADRUPLE_KIND`  | Defined in preprocessor if quadruple precision is available      |
| `ax_fc_quadruple_kind` | `yes` or `no`, for use in scripts or conditionals                |
| `HAVE_QUADRUPLE_KIND` (AM conditional) | Can be used in Automake conditionals                            |

---

## Notes

- `selected_real_kind(33, 4931)` corresponds approximately to `REAL*16` (if supported).
- Useful for enabling portable support for high-precision numerics in scientific codes.
- Works without running code (safe for cross-compilation).
- You may use the result in a Fortran module to define kind values conditionally.

---

## Example

### In `configure.ac`:
```m4
AX_FC_QUADRUPLE_KIND
```

### In `Makefile.am`:
```make
if HAVE_QUADRUPLE_KIND
  AM_CPPFLAGS += -DHAVE_QUADRUPLE_KIND
endif
```

### In a Fortran module:
```fortran
module precision_kinds
  implicit none
  integer, parameter :: f_double = selected_real_kind(15, 307)
#ifdef HAVE_QUADRUPLE_KIND
  integer, parameter :: f_quadruple = selected_real_kind(33, 4931)
#else
  ! Fallback if not available
  integer, parameter :: f_quadruple = f_double
#endif
end module precision_kinds
```

---

## See Also

- `AX_FC_DEFS` — For setting generic kind values
- `AX_FORTRAN_COMPILATION_SETUP` — Full compiler configuration

