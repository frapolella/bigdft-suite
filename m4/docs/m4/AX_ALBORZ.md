# AX_ALBORZ

**Defined in**: `alborz.m4`  
**Macro Type**: `AC_DEFUN`

## Purpose

This macro allows the user to specify the location of the Alborz library and conditionally enables build system components based on its availability. It provides a `--with-alborz` option to define the root path of Alborz manually.

---

## Arguments

- `--with-alborz=PATH`  
  Specifies the installation directory of the Alborz library (e.g., `/home/user/alborz/`).  
  Note: The path should not include linker flags like -L.

---

## Behavior

1. Initializes:
   - `ax_have_alborz="no"`

2. If `--with-alborz` is provided:
   - Sets `LIB_ALBORZ_LIBS` to the user-supplied path.
   - Sets `ax_have_alborz="yes"`

3. Defines an Automake conditional:
   - `AM_CONDITIONAL(HAVE_ALBORZ, test $ax_have_alborz = "yes")`

---

## Output Variables

| Variable          | Description                             |
|------------------|-----------------------------------------|
| `LIB_ALBORZ_LIBS` | The path provided via `--with-alborz`   |
| `HAVE_ALBORZ`     | Automake conditional enabled if found   |

---

## Notes

- This macro does not validate the contents of the provided directory (e.g., it does not check for libalborz or header files).
- It relies on the user to provide the correct directory format.
- The output variable `LIB_ALBORZ_LIBS` can be used in Makefile.am to link against Alborz if needed.
