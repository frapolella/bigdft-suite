# PKG_CHECK_EXISTS

**Defined in**: `pkg.m4`  
**Macro Type**: `AC_DEFUN`

## Purpose

This macro checks whether a package exists using `pkg-config` without modifying any compiler or linker flags. It is useful for conditional logic in `configure.ac` when a package is optional or needs to be queried.

---

## Behavior

### Syntax

```m4
PKG_CHECK_EXISTS(package-spec, [action-if-found], [action-if-not-found])
```

- `package-spec`: A `pkg-config` package specification (e.g., `libpng >= 1.2`)
- `action-if-found`: Shell commands executed if the package exists
- `action-if-not-found`: Shell commands executed if the package does not exist

---

## Detection Logic

1. Ensures `pkg-config` is available via `PKG_PROG_PKG_CONFIG`.

2. Runs:
   ```sh
   $PKG_CONFIG --exists --print-errors "$package-spec"
   ```

3. If the command succeeds (exit code 0), executes `action-if-found`.

4. If the command fails, executes `action-if-not-found`.

---

## Output

- Does not define or modify any variables.
- Pure conditional mechanism for branching logic based on package availability.

---

## Notes

- Unlike `PKG_CHECK_MODULES`, this macro does not substitute any flags or set variables.
- Ideal for optional build-time checks or feature toggles.

---

## Example

```m4
PKG_CHECK_EXISTS([libcurl], [
  AC_DEFINE([HAVE_LIBCURL], [1], [Define if libcurl is available])
], [
  AC_MSG_WARN([libcurl not found — curl support will be disabled])
])
```

---

## See Also

- `PKG_PROG_PKG_CONFIG`
- `PKG_CHECK_MODULES`
