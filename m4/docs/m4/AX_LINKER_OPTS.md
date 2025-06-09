# AX_LINKER_OPTS

**Defined in**: `dynlib.m4`  
**Macro Type**: `AC_DEFUN`

## Purpose

This macro tests the compiler’s ability to handle advanced linker flags such as `rpath` and `export-symbols`. It configures support for both Fortran and C compilers, and relies on lower-level logic provided by `AX_LD_OPT`.

---

## Behavior

1. Requires:
   - `AX_FLAG_PIC` (for setting compiler-dependent linker flags like `-Wl,` or `-rpath`)
2. For each language (Fortran and C), if RPATH support is detected:
   - Temporarily switches to that language via `AC_LANG_PUSH(...)`
   - Runs `AX_LD_OPT` twice:
     - First to test whether the RPATH option works
     - Second to test if exporting symbols is supported

3. Each test invokes `AX_LD_OPT` with:
   - Name: `"RPATH"` or `"EXPORTS"`
   - Flag to test: usually `-Wl,-rpath` or platform-dependent variation
   - Compiler (`FC` for Fortran, `CC` for C)
   - Minimal program source for testing (hello-world style)
   - Extra library paths or arguments (e.g., `PWD`)

4. After each test, the language context is restored.

---

## Dependencies

- AX_FLAG_PIC — provides variables like `ax_fc_linker_rpath` and `ax_fc_linker_export_symbols`
- AX_LD_OPT — performs the actual test compilation and result caching

---

## Output Variables

| Variable                | Description                                                |
|-------------------------|------------------------------------------------------------|
| `FC_LINK_FLAGS_RPATH`   | Set by `AX_LD_OPT` if RPATH works for Fortran linker       |
| `FC_LINK_FLAGS_EXPORTS` | Set by `AX_LD_OPT` if export-symbols works for Fortran     |
| `CC_LINK_FLAGS_RPATH`   | Set if RPATH linking is supported in C                     |
| `CC_LINK_FLAGS_EXPORTS` | Set if exporting symbols is supported in C                 |

---

## Notes

- RPATH allows the binary to encode library paths for runtime loading.
- Export-symbols control which functions or symbols are visible in the final shared object.
- These flags are crucial when creating shared libraries for cross-platform compatibility.
- This macro doesn’t substitute variables directly — `AX_LD_OPT` handles that.

---

## Example

In `configure.ac`:
```m4
AX_FLAG_PIC
AX_LINKER_OPTS
```

In `Makefile.am`:
```make
libmy.so: $(OBJS)
	$(FC) $(FCFLAGS) $(FC_LINK_FLAGS_RPATH) $(FC_LINK_FLAGS_EXPORTS) -o $@ $^
```
