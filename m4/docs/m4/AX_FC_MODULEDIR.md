# AX_FC_MODULEDIR

**Defined in**: `fortran.m4`  
**Macro Type**: `AC_DEFUN`

## Purpose

This macro defines the installation path for Fortran module files (typically `.mod` files) via the `--with-moduledir` configure option. If not specified, it defaults to the standard `includedir`.

---

## Behavior

1. Adds the option:
   ```
   --with-moduledir   Installation directory for Fortran module files [default: includedir]
   ```

2. Behavior:
   - If `--with-moduledir` is specified, uses its value as `moduledir`.
   - If not specified, sets:
     ```
     moduledir = ${includedir}
     ```

3. Substitutes the resulting value using `AC_SUBST(moduledir)` so that it can be referenced in `Makefile.am` or install targets.

---

## Output Variables

| Variable    | Description                                   |
|-------------|-----------------------------------------------|
| `moduledir` | Installation directory for Fortran `.mod` files |

---

## Notes

- Used in conjunction with `AX_FC_MOD` and `AX_FORTRAN_COMPILATION_SETUP`.
- Ensures `.mod` files are installed to a known and accessible directory.
- Can be referenced as `$(moduledir)` in Automake installation rules.

---

## Example

In `configure.ac`:
```m4
AX_FC_MODULEDIR
```

In `Makefile.am`:
```make
moduledir = $(includedir)
mod_DATA = mymod.$(FC_MOD_EXT)
```

To override the default during configuration:
```sh
./configure --with-moduledir=/custom/path/for/modules
```
