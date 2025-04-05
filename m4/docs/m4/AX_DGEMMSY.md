# AX_DGEMMSY

**Defined in**: `linalg.m4`  
**Macro Type**: `AC_DEFUN`

## Purpose

This macro determines whether the system supports the `pmmintrin.h` SSE3 intrinsic header required to enable a special `dgemmsy` implementation. It conditionally activates SIMD-enhanced matrix multiply code.

---

## Behavior

1. Adds the option:
   ```
   --enable-dgemmsy   Use dgemmsy (disabled by default)
   ```

2. If `--enable-dgemmsy` is passed:
   - Switches to the C language via `AC_LANG_PUSH(C)`
   - Appends `-msse3` to `CPPFLAGS`
   - Tests for the presence of the header:
     ```c
     #include <pmmintrin.h>
     ```
   - If present:
     - `ax_have_dgemmsy="yes"`
   - Otherwise:
     - `ax_have_dgemmsy="no"`
     - Emits a warning: "No SSE header found, dgemmsy disabled."
   - Restores original `CPPFLAGS`
   - Pops the C language context

3. Sets the conditional `USE_DGEMMSY` and substitutes the variable:
   - `DGEMMSY_CPPFLAGS="-msse3"` if supported
   - Otherwise empty

---

## Output Variables

| Variable            | Description                                        |
|---------------------|----------------------------------------------------|
| `DGEMMSY_CPPFLAGS`  | Set to `-msse3` if `pmmintrin.h` is detected       |
| `USE_DGEMMSY`       | Automake conditional, enabled only if header found |

---

## Notes

- Useful for enabling optimized linear algebra routines using SIMD on x86 platforms.
- SSE3 intrinsics must be supported by both the hardware and compiler.
- Silently falls back to standard behavior if unavailable.

---

## Example

In `configure.ac`:
```m4
AX_DGEMMSY
```

In `Makefile.am`:
```make
if USE_DGEMMSY
  AM_CPPFLAGS += $(DGEMMSY_CPPFLAGS)
endif
```
