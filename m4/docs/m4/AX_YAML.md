# AX_YAML

**Defined in**: `yaml.m4`  
**Macro Type**: `AC_DEFUN`

## Purpose

This macro detects the presence of the C-based YAML parser library (libyaml). It verifies both header (`yaml.h`) and linker (`-lyaml`) support, and stores compiler and linker flags for downstream use.

---

## Behavior

1. Adds the option:
   ```
   --with-yaml-path   Path to libyaml installation (default: system paths)
   ```

2. If a path is provided:
   - Adds `-I<path>/include` to `CPPFLAGS` for header detection.

3. Pushes C language mode and checks for:
   ```c
   #include <yaml.h>
   ```
   - If not found, errors out.

4. Restores `CPPFLAGS` and sets:
   - `LIB_YAML_CFLAGS = -I<path>/include` (if applicable)

5. Then checks for the library itself:
   - Adds `-L<path>/lib` to `LDFLAGS`
   - Links with `-lyaml` and tests for `yaml_parser_parse`
   - If not found, errors out
   - If found, sets:
     - `LIB_YAML_LIBS = -L<path>/lib -lyaml` (if applicable)

6. Restores original `LDFLAGS`

7. Substitutes values for:
   - `LIB_YAML_CFLAGS`
   - `LIB_YAML_LIBS`

---

## Output Variables

| Variable            | Description                                     |
|---------------------|-------------------------------------------------|
| `LIB_YAML_CFLAGS`   | Include flags for `yaml.h`                      |
| `LIB_YAML_LIBS`     | Linker flags for `-lyaml`                       |

---

## Notes

- This macro ensures the presence of both headers and libraries.
- It fails with `AC_MSG_ERROR` if detection fails.
- Requires C compiler detection before usage.

---

## Example

In `configure.ac`:
```m4
AX_YAML
```

In your `Makefile.am`:
```make
AM_CPPFLAGS += $(LIB_YAML_CFLAGS)
LDADD += $(LIB_YAML_LIBS)
```
