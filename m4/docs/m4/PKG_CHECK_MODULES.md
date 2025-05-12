# PKG_CHECK_MODULES

**Defined in**: `pkg.m4`  
**Macro Type**: `AC_DEFUN`

## Purpose

This macro checks for the presence of a set of packages using `pkg-config` and retrieves the corresponding compiler and linker flags for use in your build.

---

## Behavior

### Syntax

```m4
PKG_CHECK_MODULES(MODULENAME, MODULES, [action-if-found], [action-if-not-found])
```

- `MODULENAME`: Prefix for the generated variables
- `MODULES`: Package specification for `pkg-config` (e.g., `glib-2.0 >= 2.22`)
- `action-if-found`: Optional shell code to execute if the package is found
- `action-if-not-found`: Optional shell code to execute if the package is not found

---

## Output Variables

This macro defines the following `AC_SUBST` variables:

| Variable              | Description                                      |
|-----------------------|--------------------------------------------------|
| `MODULENAME_CFLAGS`   | Compiler flags retrieved from `pkg-config`       |
| `MODULENAME_LIBS`     | Linker flags retrieved from `pkg-config`         |
| `MODULENAME_PKG_ERRORS` | Error message if package check fails           |

---

## Detection Logic

1. Requires `PKG_PROG_PKG_CONFIG` to ensure `pkg-config` is available.

2. Uses `_PKG_CONFIG` to fetch:
   - Compiler flags: `$PKG_CONFIG --cflags MODULES`
   - Linker flags: `$PKG_CONFIG --libs MODULES`

3. If `pkg-config` fails:
   - Collects error messages via `--print-errors` or `--short-errors`
   - Displays them in `config.log`
   - Executes `action-if-not-found` or aborts with `AC_MSG_ERROR`

4. If `pkg-config` is not found or too old:
   - Fails unless `action-if-not-found` is given

5. If successful:
   - Stores flags in `MODULENAME_CFLAGS` and `MODULENAME_LIBS`
   - Executes `action-if-found` if given

---

## Notes

- You can override results by setting `MODULENAME_CFLAGS` and `MODULENAME_LIBS` manually before calling this macro.
- Best used to simplify discovery of external dependencies managed via `pkg-config`.

---

## Example

```m4
PKG_CHECK_MODULES([LIBXML], [libxml-2.0 >= 2.9], [
  AC_DEFINE([HAVE_LIBXML], [1], [Define if libxml2 is available])
], [
  AC_MSG_WARN([libxml2 not found — XML support will be disabled])
])
```

---

## See Also

- `PKG_PROG_PKG_CONFIG`
- `PKG_CHECK_EXISTS`
