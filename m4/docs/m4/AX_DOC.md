# AX_DOC

**Defined in**: `doc.m4`  
**Macro Type**: `AC_DEFUN`

## Purpose

Sets up rules for enabling and building documentation if requested.

## Arguments

- `--enable-doc`: Enable documentation generation (default: no).

## Output Variables

| Variable | Description |
|----------|-------------|
| `ENABLE_DOC` | Automake conditional enabled when documentation generation is enabled. |

## Notes

Use this macro to conditionally include documentation targets in your Makefiles.
