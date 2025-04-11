# AX_FC_TYPE_MISMATCH

**Defined in**: `fortran.m4`  
**Macro Type**: `AC_DEFUN`

## Purpose

This macro checks whether the Fortran compiler allows calling a subroutine with arguments of different types (e.g., `INTEGER` and `CHARACTER`) without issuing an error, or if a special flag is required to allow this behavior.

---

## Behavior

1. Pushes Fortran language mode and ensures a Fortran compiler is available.
2. Attempts to compile the following code:
   ```fortran
   program test
     external :: f_loc
     integer :: arg1
     character(len = 128) :: arg2

     call f_loc(arg1)
     call f_loc(arg2)
   end program test
   ```
3. If compilation succeeds:
   - Type mismatches are allowed silently.
   - Sets: `ax_fc_type_mismatch=""`

4. If compilation fails:
   - Attempts to compile again with:
     ```
     FCFLAGS += -fallow-argument-mismatch
     ```
   - If successful, sets:
     - `ax_fc_type_mismatch = -fallow-argument-mismatch`
   - Otherwise, raises an error:
     ```
     AC_MSG_ERROR([Cannot compile sources with argument mismatch. Fix your compiler.])
     ```

5. Appends the result to the global `FCFLAGS`.

---

## Output Variables

| Variable              | Description                                                 |
|------------------------|-------------------------------------------------------------|
| `FCFLAGS`             | May be augmented with `-fallow-argument-mismatch` if needed |

---

## Notes

- Some newer Fortran compilers (e.g., gfortran 10+) issue errors on type mismatch.
- This macro ensures backward compatibility with older coding practices.
- Fatal error if compiler cannot be made to accept the mismatched types.

---

## Example

In `configure.ac`:
```m4
AX_FC_TYPE_MISMATCH
```

This ensures that mismatched type subroutine calls are accepted, or flags are applied to allow them.
