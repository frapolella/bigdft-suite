# AM_CHECK_PYMOD

**Defined in**: `python.m4`  
**Macro Type**: `AC_DEFUN`

## Purpose

This macro checks whether a specific Python module is available and importable by the Python interpreter configured via `AM_PATH_PYTHON`. It optionally tests for the presence of a given attribute inside the module.

---

## Behavior

### Syntax

```m4
AM_CHECK_PYMOD(module[, attribute], [action-if-found], [action-if-not-found])
```

- `module`: Name of the Python module to import (e.g., `yaml`, `numpy`, `sys`)
- `attribute`: Optional attribute to test within the module (e.g., `__version__`)
- `action-if-found`: Shell commands executed if the import (and attribute) succeeds
- `action-if-not-found`: Shell commands executed if the import fails

### Operation

1. Constructs a Python snippet:
   - If `attribute` is empty:
     ```python
     try:
         import <module>
     except ImportError:
         sys.exit(1)
     sys.exit(0)
     ```
   - If `attribute` is provided:
     ```python
     import <module>
     <module>.<attribute>
     ```

2. Executes it with `$PYTHON -c` and checks for success:
   - If successful, sets `py_cv_mod_<module>[_attribute] = yes`
   - If it fails, sets `= no`

3. Calls the corresponding user-provided shell action:
   - `action-if-found` or `action-if-not-found`

4. Results are cached for reuse in repeated builds.

---

## Output Variables

| Variable                            | Description                                               |
|-------------------------------------|-----------------------------------------------------------|
| `py_cv_mod_<mod>[_attr]`            | `yes` or `no` indicating import success                   |

---

## Notes

- Relies on `AM_PATH_PYTHON` to detect Python interpreter
- Commonly used to check for modules like `yaml`, `numpy`, `scipy`, etc.
- Works with both Python 2 and 3 depending on `$PYTHON`

---

## Example

```m4
AM_CHECK_PYMOD(numpy, , [
  AC_DEFINE([HAVE_PYTHON_NUMPY], [1], [Define if NumPy is available])
], [
  AC_MSG_WARN([NumPy not found — some features will be disabled])
])
```

This example will define `HAVE_PYTHON_NUMPY` if NumPy is importable, and emit a warning otherwise.

---

## See Also

- `AM_CHECK_PYTHON_HEADERS` — Check for Python.h availability
- `AX_PYTHON_DEV` — Full Python developer environment setup
