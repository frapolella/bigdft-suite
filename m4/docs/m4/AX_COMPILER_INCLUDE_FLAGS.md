# AX_COMPILER_INCLUDE_FLAGS

**Defined in**: `fortran.m4`  
**Macro Type**: `AC_DEFUN`

## Purpose

This macro checks whether environment variables such as `C_INCLUDE_PATH` contain paths that should be added to the compiler's include flags (e.g., `CFLAGS`, `FCFLAGS`). If so, it appends the relevant `-I` paths to the appropriate `_AC_LANG_PREFIX[]FLAGS`.

---

## Behavior

1. Checks the current language (`_AC_LANG_PREFIX[]FLAGS`) — e.g., `CFLAGS`, `FCFLAGS`, etc.
2. Retrieves the value of `C_INCLUDE_PATH` from the environment.
3. Iterates through colon-separated paths in `C_INCLUDE_PATH`:
   - If a path is not already in the current flag string, it adds `-I<path>` to the flags.

4. Finally, sets:
   - `_AC_LANG_PREFIX[]FLAGS += -I<path1> -I<path2> ...`

5. Displays status via:
   ```sh
   AC_MSG_CHECKING([for other include flags of FCFLAGS])
   AC_MSG_RESULT("Provided value=...")
   AC_MSG_RESULT("Completed values=...")
   ```

---

## Output Variables

| Variable                 | Description                                         |
|--------------------------|-----------------------------------------------------|
| `FCFLAGS`, `CFLAGS`, etc | Appended with `-I<path>` entries if not already set |

---

## Notes

- Helps ensure include paths from environment are respected.
- Particularly useful when building with non-standard library/include paths.
- Should be called after defining the compiler and language context.

---

## Example

In `configure.ac`:
```m4
AX_COMPILER_INCLUDE_FLAGS
```

If the environment includes:
```sh
export C_INCLUDE_PATH=/usr/local/include:/opt/include
```

Then `CFLAGS` becomes:
```sh
CFLAGS="-I/usr/local/include -I/opt/include"
```
