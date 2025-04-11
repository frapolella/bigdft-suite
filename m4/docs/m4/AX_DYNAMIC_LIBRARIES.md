# AX_DYNAMIC_LIBRARIES

**Defined in**: `dynlib.m4`  
**Macro Type**: `AC_DEFUN`

## Purpose

This macro provides a high-level wrapper to enable or disable dynamic/shared library builds for a project. It checks the compiler capabilities, required flags, and linker behavior to ensure a consistent shared build environment for Fortran and C/C++ code.

---

## Arguments

```m4
AX_DYNAMIC_LIBRARIES([default], [function], [dep-libs])
```

- `$1`: Default setting ("yes" or "no") if `--enable-dynamic-libraries` is not specified
- `$2`: Name of a Fortran subroutine to test dependency linkage (optional)
- `$3`: Additional libraries to test with the subroutine call (e.g., `-lmylib`)

---

## Behavior

1. Adds the option:
   ```
   --enable-dynamic-libraries   Enable building of dynamic libraries (default: disabled)
   ```

2. If enabled:
   - Requires:
     - `AX_FLAG_PIC`
     - `AX_FC_BUILD_SHARED`
     - `AX_CC_BUILD_SHARED`
     - `AX_LINKER_OPTS`
   - (Note: RPATH macros are commented out)

3. If any critical PIC or shared build flags are missing, it disables shared library support with a warning.

4. If `dep-libs` and `function` are provided:
   - Compiles a test shared object and links against `dep-libs` with a test subroutine calling `$2`.
   - If that fails, dynamic builds are disabled.

5. If all tests succeed:
   - Appends `PIC` flags to C, C++, and Fortran flags if not already included

6. If the user explicitly requested dynamic libraries (`--enable-dynamic-libraries`) and it fails:
   - Raises a fatal error

7. Defines Automake conditional:
   ```
   AM_CONDITIONAL([BUILD_DYNAMIC_LIBS], [test "x$ax_build_dynamic" = "xyes"])
   ```

---

## Output Variables

| Variable             | Description                                                |
|----------------------|------------------------------------------------------------|
| `BUILD_DYNAMIC_LIBS` | Automake conditional — set if dynamic build is enabled     |

---

## Notes

- This macro is a convenience wrapper for enabling full shared-library compilation logic.
- It integrates detection macros for PIC, linker flags, and build support for both Fortran and C.
- A runtime dependency test ensures that dependent libraries are compatible with shared builds.
- If dynamic linking is not viable, and was not explicitly requested, it silently disables shared builds.

---

## Example Usage

In your `configure.ac`:
```m4
AX_DYNAMIC_LIBRARIES([yes], [my_subroutine], [-lmylib])
```

In `Makefile.am`:
```make
if BUILD_DYNAMIC_LIBS
  libfoo_so_SOURCES = foo.f90
  libfoo_so_LDFLAGS = $(FC_BUILD_SHARED)
endif
```
