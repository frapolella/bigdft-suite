# AX_FC_RECL_KIND

**Defined in**: `flush.m4`  
**Macro Type**: `AC_DEFUN`

## Purpose

This macro detects whether the Fortran compiler supports the use of `selected_int_kind(16)` (typically `INTEGER(16)`) for the `recl=` parameter in the `INQUIRE` statement. It determines the correct kind value to use for large record lengths in unformatted I/O.

---

## Behavior

1. Displays:
   ```
   checking for selected_int_kind accepted for recl parameter in inquire Fortran statement
   ```

2. Pushes the Fortran language and requires a Fortran compiler.

3. Creates and compiles the following test program:
   ```fortran
   program inq
     implicit none
     integer, parameter :: unt=16 ! test a closed unit
     integer, parameter :: k8=selected_int_kind(16)
     integer :: ierr
     integer(k8) :: recl_file

     recl_file = int(-1234567891, k8)
     inquire(unit=unt, recl=recl_file, iostat=ierr)
   end program inq
   ```

4. By default, assumes:
   ```
   ax_fc_recl_kind="8"
   ```

5. If the test compiles successfully:
   ```
   ax_fc_recl_kind="16"
   ```

6. Cleans up `recltest*` temporary files and pops the language context.

7. Substitutes the result:
   ```m4
   AC_SUBST(ax_fc_recl_kind)
   ```

---

## Output Variables

| Variable          | Description                                          |
|-------------------|------------------------------------------------------|
| `ax_fc_recl_kind` | Value of kind to use for `recl` parameter (8 or 16)  |

---

## Notes

- On some compilers, a 16-byte integer is required to represent large unformatted record lengths.
- This macro allows code to adapt to compilers that require `INTEGER(16)` for `recl=`.
- The actual read/write routines can use this value to ensure compatibility.

---

## Example

In `configure.ac`:
```m4
AX_FC_RECL_KIND
```

In your Fortran module:
```fortran
integer, parameter :: recl_kind = ax_fc_recl_kind
```

Or passed via a preprocessor definition:
```make
AM_CPPFLAGS += -DRECL_KIND=$(ax_fc_recl_kind)
```
