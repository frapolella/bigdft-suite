# AX_AMBERTOOLS

**Defined in**: `amber.m4`  
**Macro Type**: `AC_DEFUN`

## Purpose

This macro enables conditional use of the AmberTools library suite in the build system. It checks for the presence of the `nab` compiler and allows the user to specify the location of AmberTools libraries. If found, it sets the appropriate linking flags and activates a corresponding Automake conditional.

---

## Arguments

- `--with-ambertools=PATH`  
  Specifies the path to the AmberTools library directory.  
  Note: Do not prefix the path with -L; provide a plain directory path.

---

## Behavior

1. Uses `AC_PATH_PROG` to locate the `nab` compiler and defines the `NAB` variable.
2. If the `--with-ambertools` argument is provided:
   - Sets `LIB_AMBERTOOLS_LIBS` to a hardcoded list of library link flags, using the provided path.
   - Checks if the `nab` compiler was found.
     - If not, the macro halts configuration with an error.
   - If found, it sets:
     - `ax_have_amber="yes"`

3. Defines Automake conditional:
   - `HAVE_AMBERTOOLS` is enabled if the required libraries and compiler are found.

---

## Output Variables

| Variable              | Description                                                       |
|------------------------|-------------------------------------------------------------------|
| `NAB`                  | Full path to the `nab` compiler, found via `AC_PATH_PROG`         |
| `LIB_AMBERTOOLS_LIBS`  | Linker flags pointing to AmberTools libraries                     |
| `HAVE_AMBERTOOLS`      | Automake conditional for optional AmberTools support              |

---

## Notes

- The macro is labeled as “experimental” and assumes specific library names (`-lsff`, `-lnab`, `-lpbsa`, etc.).
- It provides minimal validation and assumes the provided directory contains all required libraries.
- Useful for scientific applications that leverage AmberTools for molecular modeling or dynamics.
