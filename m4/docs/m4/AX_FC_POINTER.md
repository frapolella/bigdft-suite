# AX_FC_POINTER

**Defined in**: `fortran.m4`  
**Macro Type**: `AC_DEFUN`

## Purpose

This macro determines how Fortran compilers implement the internal memory layout of multidimensional pointer arrays. It calculates the shift and size between pointer elements for 1D to 5D arrays to ensure interoperability with C code or advanced pointer arithmetic.

---

## Behavior

1. For each dimensionality (1D to 5D):
   - Generates a Fortran subroutine that:
     - Defines a `type` containing a `pointer` array
     - Allocates and accesses elements via an interface to a C subroutine
   - Compiles and links it
   - Defines a matching C subroutine (`inqPt`) that:
     - Measures the byte offset and spacing between pointer elements
     - Computes the `shift` (index offset) and `size` (span of memory)

2. If cross-compiling:
   - Uses default values:
     - 1D → size=6, 2D → 9, 3D → 12, 4D → 15, 5D → 18

3. Results are extracted from runtime output and stored:
   - `F90_XD_POINTER_SHIFT`
   - `F90_XD_POINTER_SIZE`  
   Where `XD` is 1D, 2D, … 5D

4. Sets substitutions:
   - `AC_SUBST(F90_1D_POINTER_SHIFT)`
   - `AC_SUBST(F90_1D_POINTER_SIZE)`
   - … and so on for all 5 dimensions

---

## Output Variables

| Variable                   | Description                                    |
|----------------------------|------------------------------------------------|
| `F90_XD_POINTER_SHIFT`     | Offset from base pointer to first element      |
| `F90_XD_POINTER_SIZE`      | Total number of pointer slots used             |

---

## Notes

- This macro is essential when mixing Fortran/C for pointer-based data structures.
- Can affect MPI buffers, memory alignment, or GPU offload mappings.
- Must be used in conjunction with the actual Fortran/C interface wrappers.

---

## Example

In `configure.ac`:
```m4
AX_FC_POINTER
```

In `Makefile.am`, to pass the shift to a build:
```make
AM_CPPFLAGS += -DF90_1D_POINTER_SHIFT=$(F90_1D_POINTER_SHIFT)
```
