# AX_LD_OPT

**Defined in**: `dynlib.m4`  
**Macro Type**: `AC_DEFUN`

## Purpose

This macro tests whether a specific linker flag (e.g. `-rpath`, `-export-dynamic`) is accepted by a compiler when building Fortran or C binaries. It is used internally by other macros like `AX_LINKER_OPTS` and `AX_DYNAMIC_LIBRARIES`.

---

## Arguments

```m4
AX_LD_OPT([NAME], [FLAG], [LANG], [SOURCE], [SUFFIX])
```

- `$1` (`NAME`): A name to describe the linker option being tested (e.g., `RPATH`, `EXPORTS`)
- `$2` (`FLAG`): The linker flag to test (e.g., `-rpath=...`)
- `$3` (`LANG`): Compiler type — either `FC` or `CC`
- `$4` (`SOURCE`): Source code to use in the test
- `$5` (`SUFFIX`): Additional string to append to the test (e.g., a path or argument)

---

## Behavior

1. Requires `AX_FLAG_PIC` (for `ax_fc_linker_wl` which provides `-Wl,`).
2. Displays a checking message:
   ```
   checking for linker option to specify -rpath to FC
   ```
3. Saves current `LDFLAGS`, appends the test flag:
   ```sh
   LDFLAGS="$LDFLAGS ${ax_fc_linker_wl}$2$5"
   ```
4. Attempts to link a binary using the supplied source code.
5. If the test succeeds:
   - Sets: `ax_<LANG>_<NAME> = ${ax_fc_linker_wl}$2`
   - Substitutes: `<LANG>_<NAME>` with this value
6. If it fails:
   - Sets: `ax_<LANG>_<NAME> = no`
   - Issues a warning: linker does not accept option

---

## Output Variables

| Variable         | Description                                                     |
|------------------|-----------------------------------------------------------------|
| `<LANG>_<NAME>`  | Substituted only if flag is accepted (e.g., `FC_RPATH`, `CC_EXPORTS`) |

---

## Notes

- This macro is generic and can be reused to test any flag that must be passed to the linker.
- Most commonly used with `-Wl,-rpath` or other shared object–related flags.
- Ensures safe conditional use of advanced linking behavior in cross-platform builds.

---

## Example

```m4
AX_LD_OPT([RPATH], [-rpath], [FC], [AC_LANG_SOURCE([[program test; end]])], [=$PWD])
```

This sets `FC_RPATH` if the Fortran compiler accepts `-rpath=$PWD` via `-Wl,`.
