# AM_CHECK_PYTHON_HEADERS

**Defined in**: `python.m4`  
**Macro Type**: `AC_DEFUN`

## Purpose

This macro checks whether the Python C development headers (especially `Python.h`) are available for building C or C++ Python extensions. It is a key step in enabling Python bindings for native code.

---

## Behavior

### Syntax

```m4
AM_CHECK_PYTHON_HEADERS([action-if-found], [action-if-not-found])
```

- `action-if-found`: Executed if `Python.h` is found and usable
- `action-if-not-found`: Executed if headers or libraries are not found

---

## Internal Steps

1. Requires `AM_PATH_PYTHON` to detect the Python interpreter

2. Computes include path flags (`PYTHON_INCLUDES`) by:
   - Using `--with-python-prefix` if provided
   - Otherwise, detecting `sys.prefix` and `sys.exec_prefix` via Python

3. Attempts to obtain include flags:
   - If `$PYTHON-config --includes` is executable, use it
   - Otherwise, fall back to:
     ```
     -I${prefix}/include/python${PYTHON_VERSION}
     ```

4. Pushes C language context and attempts to compile:
   ```c
   #include <Python.h>
   ```
   using `CPPFLAGS += $PYTHON_INCLUDES`

5. If compilation succeeds:
   - Executes `action-if-found`
   - Restores `CPPFLAGS`
   - Also links with `-lpython${PYTHON_VERSION}` by checking:
     ```m4
     AC_CHECK_LIB(pythonX.Y, Py_Initialize)
     ```
     and sets `PYTHON_LIBS` accordingly

6. If any of the above steps fail:
   - Executes `action-if-not-found`

---

## Output Variables

| Variable          | Description                                               |
|-------------------|-----------------------------------------------------------|
| `PYTHON_INCLUDES` | Include flags for headers (e.g., `-I/usr/include/python3.9`) |
| `PYTHON_LIBS`     | Link flags for Python (e.g., `-lpython3.9`)                 |

---

## Notes

- Used inside larger macros like `AX_PYTHON_DEV`
- Will fail if `Python.h` is not available (e.g., missing python-dev package)
- Ensures that both headers and libraries are functional

---

## Example

In `configure.ac`:
```m4
AM_CHECK_PYTHON_HEADERS(
  [AC_DEFINE([HAVE_PYTHON], [], [Define if Python.h is available])],
  [AC_MSG_WARN([Python development headers not found])]
)
```

In your `Makefile.am`:
```make
AM_CPPFLAGS += $(PYTHON_INCLUDES)
LDADD += $(PYTHON_LIBS)
```
