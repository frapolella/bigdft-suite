# AX_CC_RPATH

**Defined in**: `dynlib.m4`  
**Macro Type**: `AC_DEFUN`

## Purpose

This macro detects the correct compiler flag to pass an `rpath` (runtime library path) to the C compiler linker. It ensures binaries can locate shared libraries at runtime without requiring `LD_LIBRARY_PATH`.

---

## Behavior

1. Requires:
   - `AX_FLAG_PIC`, which defines linker wrapper variables like `ax_cc_linker_wl` and `ax_cc_linker_rpath`
2. Switches to C language via `AC_LANG_PUSH(C)`
3. Defines a helper shell function `cc_test_rpath()`:
   - Temporarily modifies `LDFLAGS` by appending `${ax_cc_linker_wl}${ax_cc_linker_rpath}$PWD`
   - Attempts to compile a test program:
     ```c
     int main() {{
       return 0;
     }}
     ```
   - If successful, sets `ax_cc_rpath = "${ax_cc_linker_wl}${ax_cc_linker_rpath}"`
   - Otherwise, sets `ax_cc_rpath = "no"`
4. Displays the test result with `AC_MSG_RESULT`
5. If a valid flag was found:
   - Substitutes it via `AC_SUBST([CC_RPATH], [$ax_cc_rpath])`
6. If not, issues a warning

---

## Output Variables

| Variable    | Description                                                |
|-------------|------------------------------------------------------------|
| `CC_RPATH`  | Valid linker flag for encoding rpath for the C compiler    |

---

## Notes

- Often used when building shared libraries to embed the location of dependencies.
- Relies on lower-level information from `AX_FLAG_PIC` for platform-specific linker wrappers.
- This macro does not fail if rpath support is missing — it silently disables `CC_RPATH`.

---

## Example

In `configure.ac`:
```m4
AX_FLAG_PIC
AX_CC_RPATH
```

In your `Makefile.am`:
```make
my_c_program_LDFLAGS = $(CC_RPATH)
```
