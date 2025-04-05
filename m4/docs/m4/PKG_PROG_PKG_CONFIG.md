# PKG_PROG_PKG_CONFIG

**Defined in**: `pkg.m4`  
**Macro Type**: `AC_DEFUN`

## Purpose

This macro detects the availability of the `pkg-config` tool and ensures that it meets a minimum version requirement. It is a prerequisite for using other `pkg-config` macros like `PKG_CHECK_MODULES` or `PKG_CHECK_EXISTS`.

---

## Behavior

### Syntax

```m4
PKG_PROG_PKG_CONFIG([minimum-version])
```

- `minimum-version` (optional): The minimum required version of `pkg-config`. Default is `0.9.0`.

---

## Detection Steps

1. Allows the user to override the default tool using:
   ```sh
   PKG_CONFIG=/path/to/pkg-config ./configure
   ```
   This is parsed via `AC_ARG_VAR`.

2. If `PKG_CONFIG` was not already set by the user:
   - Uses `AC_PATH_TOOL` to search for `pkg-config` in the system PATH.

3. If `pkg-config` was found:
   - Checks that it meets the minimum version requirement using:
     ```sh
     pkg-config --atleast-pkgconfig-version $version
     ```

4. If the version is too old:
   - Empties the `PKG_CONFIG` variable and disables pkg-config detection.

---

## Output Variables

| Variable       | Description                                 |
|----------------|---------------------------------------------|
| `PKG_CONFIG`   | Path to the `pkg-config` binary (or empty if not usable) |

---

## Notes

- This macro is a prerequisite for all other macros that use `pkg-config`.
- It allows the user to override `PKG_CONFIG` through the environment.
- The default minimum version is `0.9.0`, but can be overridden.

---

## Example

In `configure.ac`:

```m4
PKG_PROG_PKG_CONFIG([0.29])
```

In shell:

```sh
PKG_CONFIG=/opt/custom/bin/pkg-config ./configure
```

---

## See Also

- `PKG_CHECK_MODULES`
- `PKG_CHECK_EXISTS`
- `_PKG_SHORT_ERRORS_SUPPORTED`
