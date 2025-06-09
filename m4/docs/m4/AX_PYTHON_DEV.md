# AX_PYTHON_DEV

**Defined in**: `python.m4`  
**Macro Type**: `AC_DEFUN`

## Purpose

This macro sets up a Python developer environment for projects that compile Python bindings or link with the Python C API. It checks for the presence of Python, development headers, numpy support, and generates appropriate compiler and linker flags.

---

## Behavior

1. Adds option:
   ```sh
   --with-python
   ```
   to enable or disable Python support (defaults to `"no"` if not provided).

2. If enabled:
   - First attempts:
     ```sh
     PKG_CHECK_MODULES(PYTHON, python3-embed numpy)
     ```
     to gather all flags from `pkg-config`.

   - If that fails:
     - Falls back to:
       - `AM_PATH_PYTHON` for interpreter
       - `AM_CHECK_PYTHON_HEADERS` for Python.h

3. If development headers found:
   - Defines `HAVE_PYTHON`

4. Checks for `numpy/ndarrayobject.h`:
   - If found:
     - Defines `HAVE_PYTHON_NUMPY`
     - Appends `--with-numpy-incs` if provided

5. Sets:
   - `PYTHON_INCLUDES` and `PYTHON_LIBS`
   - Substitutes both via `AC_SUBST`

6. Defines Automake conditional:
   ```m4
   AM_CONDITIONAL([HAVE_PYTHON], [test x"$ax_have_python" = x"yes"])
   ```

---

## Output Variables

| Variable           | Description                                         |
|--------------------|-----------------------------------------------------|
| `PYTHON_INCLUDES`  | Compiler flags for Python and numpy includes        |
| `PYTHON_LIBS`      | Linker flags for embedding Python                   |
| `HAVE_PYTHON`      | C macro defined if Python headers are available     |
| `HAVE_PYTHON_NUMPY`| C macro defined if numpy/ndarrayobject.h is found   |

---

## Notes

- Provides fallback path in case `pkg-config` fails.
- Compatible with both Python 2 and 3 if supported by system.
- Does not install anything, only detects presence.

---

## Example

In `configure.ac`:
```m4
AX_PYTHON_DEV
```

In `Makefile.am`:
```make
if HAVE_PYTHON
  AM_CPPFLAGS += $(PYTHON_INCLUDES)
  LDADD += $(PYTHON_LIBS)
endif
```

---

## See Also

- `AM_CHECK_PYMOD` — check for Python modules
- `AM_CHECK_PYTHON_HEADERS` — check for `Python.h`
