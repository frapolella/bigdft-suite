# _PKG_SHORT_ERRORS_SUPPORTED

**Defined in**: `pkg.m4`  
**Macro Type**: `AC_DEFUN` (internal helper macro)

## Purpose

This internal macro checks whether the `pkg-config` tool supports the `--short-errors` flag, which produces cleaner error messages for package detection failures.

---

## Behavior

### Syntax

```m4
_PKG_SHORT_ERRORS_SUPPORTED
```

---

## Detection Logic

1. Ensures `pkg-config` is available using `PKG_PROG_PKG_CONFIG`.

2. Tests whether the version of `pkg-config` is at least `0.20` using:
   ```sh
   $PKG_CONFIG --atleast-pkgconfig-version 0.20
   ```

3. If supported, sets:
   ```sh
   _pkg_short_errors_supported=yes
   ```

   Otherwise:
   ```sh
   _pkg_short_errors_supported=no
   ```

---

## Output Variables

| Variable                     | Description                                 |
|------------------------------|---------------------------------------------|
| `_pkg_short_errors_supported`| Internal shell variable (yes/no)            |

---

## Notes

- Used internally by `PKG_CHECK_MODULES` to decide whether to use `--short-errors`.
- Not meant to be invoked directly in user `configure.ac` scripts.
- Helps to produce more concise messages on `pkg-config` failures.

---

## Example (internal use)

```m4
if test $_pkg_short_errors_supported = yes; then
  PKG_CONFIG_FLAGS="--short-errors"
fi
```

---

## See Also

- `PKG_PROG_PKG_CONFIG`
- `PKG_CHECK_MODULES`
