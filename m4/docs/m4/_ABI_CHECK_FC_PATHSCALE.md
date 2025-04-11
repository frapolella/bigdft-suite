# _ABI_CHECK_FC_PATHSCALE

**Defined in**: `fortran.m4`  
**Macro Type**: `AC_DEFUN`

## Purpose

Performs ABI compatibility check for the PathScale Fortran compiler.

## Arguments

None

## Behavior

1. Detects and verifies compiler-specific behavior or flags.
2. May compile small test programs or evaluate macros.
3. Used to establish consistent ABI compatibility in downstream logic.

## Output Variables

None

## Notes

Typically not invoked directly but called by AX_ABI_CHECK or related macros.
