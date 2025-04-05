# AX_FC_RECL_KIND

**Defined in**: `flush.m4`  
**Macro Type**: `AC_DEFUN`

## Purpose

Checks the kind of the RECL= specifier used by the Fortran compiler.

## Arguments

None

## Behavior

1. Attempts to compile test programs with RECL= using INTEGER(KIND=4) and INTEGER(KIND=8).
2. Sets the variable `FC_RECL_KIND` to the working kind type.
3. If both fail, configuration issues a warning.

## Output Variables

| Variable | Description |
|----------|-------------|
| `FC_RECL_KIND` | Set to the kind type (4 or 8) accepted by the compiler's RECL= statement. |

## Notes

RECL= specifies record length in unformatted I/O. This macro ensures the value passed is compliant with compiler expectations.
