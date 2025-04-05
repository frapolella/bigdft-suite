# _ABI_CHECK_FC_EXIT

**Defined in**: `fortran.m4`  
**Macro Type**: `AC_DEFUN`

## Purpose

Performs a compiler test to ensure proper support for 'stop' or 'exit' statements.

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
