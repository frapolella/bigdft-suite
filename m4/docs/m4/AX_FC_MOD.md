# AX_FC_MOD

**Defined in**: `fortran.m4`  
**Macro Type**: `AC_DEFUN`

## Purpose

This macro detects whether the Fortran compiler supports modules, and determines how `.mod` files are named and written (including case sensitivity and file extension). It sets up Automake conditionals and substitution variables accordingly.

---

## Behavior

1. Pushes Fortran language mode.
2. Requires `AC_PROG_FC`.
3. Tries to compile the following minimal Fortran module:
   ```fortran
   module modtest
     integer, public :: value
   end module modtest
   ```

4. If compilation fails:
   - Raises an error: "Fortran compiler cannot compile modules."

5. If successful:
   - Checks the filesystem for presence of any of these files:
     - `modtest.mod`
     - `modtest.MOD`
     - `MODTEST.MOD`
     - `MODTEST.mod`

   - Based on which file exists, determines:
     - The extension (`mod` or `MOD`)
     - Whether the module name is capitalized (`modtest` vs `MODTEST`)
     - The compiler’s `.mod` file naming scheme (`module` or `MODULE`)

6. Sets variables:
   - `FC_MOD_EXT`: either `mod` or `MOD`
   - `FC_MOD_CAPITALIZE`: `yes` or `no`
   - Automake conditional: `FC_MOD_CAPITALIZE`

7. Outputs result via:
   ```
   checking for module output in Fortran... MODULE.MOD
   ```

---

## Output Variables

| Variable              | Description                                                   |
|------------------------|---------------------------------------------------------------|
| `FC_MOD_EXT`          | File extension used for Fortran modules (`mod` or `MOD`)       |
| `FC_MOD_CAPITALIZE`   | `yes` if module names are capitalized in filenames             |
| `FC_MOD_CAPITALIZE` (Automake) | Automake conditional, set based on capitalization style     |

---

## Notes

- This macro is useful for building and installing `.mod` files with correct file naming.
- Particularly relevant when modules are installed or copied across systems.
- Used in conjunction with `AX_FORTRAN_COMPILATION_SETUP`.

---

## Example

In `configure.ac`:
```m4
AX_FC_MOD
```

In `Makefile.am`:
```make
moduledir = $(includedir)
mod_DATA = $(MODULES)
if FC_MOD_CAPITALIZE
  MODULES = MYMOD.$(FC_MOD_EXT)
else
  MODULES = mymod.$(FC_MOD_EXT)
endif
```
