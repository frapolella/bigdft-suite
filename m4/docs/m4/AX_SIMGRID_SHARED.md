# AX_SIMGRID_SHARED

**Defined in**: `defs.m4`  
**Macro Type**: `AC_DEFUN`

## Purpose

Enables support for using the shared version of the SimGrid library.

## Arguments

- `--enable-simgrid-shared`: Enable use of SimGrid shared libraries (default: no).

## Output Variables

| Variable | Description |
|----------|-------------|
| `USE_SIMGRID_SHARED` | Automake conditional enabled if SimGrid shared mode is requested. |

## Notes

This macro does not validate the existence of SimGrid. It sets a conditional based on user intent.
