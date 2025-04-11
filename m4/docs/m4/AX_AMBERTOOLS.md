# AX_AMBERTOOLS

**Defined in**: `amber.m4`  
**Macro Type**: Inline AC logic (no AC_DEFUN wrapper)

## Purpose

This macro checks for the availability of the AmberTools molecular modeling toolkit and configures the appropriate library and compiler paths if provided.

---

## Behavior

### Syntax

```m4
AX_AMBERTOOLS
```

This macro is intended to be used directly inside `configure.ac` as inline logic.

---

## Detection Logic

1. Searches for the `nab` compiler using:
   ```m4
   AC_PATH_PROG([NAB], [nab])
   ```

2. Accepts an optional user-provided library path using:
   ```sh
   --with-ambertools=/path/to/lib
   ```

3. If the path is provided:
   - Defines:
     ```
     LIB_AMBERTOOLS_LIBS = -L<path> -lsff -lnab -lpbsa -lcifparse -lrism -lfftw3 -larpack
     ```
   - If `nab` was not found on the system:
     - Emits an error:
       ```sh
       "Path to ambertools library is given by user, but nab compiler was not found on the machine."
       ```

4. If both the library path and the `nab` compiler are found:
   - Sets `ax_have_amber=yes`
   - Defines Automake conditional: `HAVE_AMBERTOOLS`

---

## Output Variables

| Variable             | Description                                                  |
|----------------------|--------------------------------------------------------------|
| `NAB`                | Full path to `nab` AmberTools compiler                        |
| `LIB_AMBERTOOLS_LIBS`| Linker flags for AmberTools libraries (if path is given)     |
| `HAVE_AMBERTOOLS`    | Automake conditional: true if AmberTools is usable           |

---

## Notes

- This macro is minimal and does not use `AX_PACKAGE`.
- It assumes the user knows where AmberTools is installed and provides the path manually.
- No version checking is performed.

---

## Example

In `configure.ac`:
```m4
AX_AMBERTOOLS
```

In `Makefile.am`:
```make
if HAVE_AMBERTOOLS
  LDADD += $(LIB_AMBERTOOLS_LIBS)
endif
```

During configuration:
```sh
./configure --with-ambertools=/home/user/amber20/lib
```
