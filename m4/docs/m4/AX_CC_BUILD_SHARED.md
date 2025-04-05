# AX_CC_BUILD_SHARED

**Defined in**: `dynlib.m4`  
**Macro Type**: `AC_DEFUN`

## Purpose

This macro detects whether the C compiler can build shared libraries and determines the correct compiler flag to do so. It is used to enable `.so` (or equivalent) creation in portable software projects.

---

## Behavior

1. **Requires**:
   - `AX_FLAG_PIC` for position-independent code flags and linker wrappers
2. **Switches to C language** using `AC_LANG_PUSH(C)`
3. **Generates a test C source** (`conftest.c`) that defines:
   ```c
   extern int testint = 5;
   void mtrace_init(int val) {
     testint = val;
   }
   ```
4. **Compiles to object file** using:
   ```sh
   $CC $CFLAGS $ax_cc_pic -c conftest.c -o conftest.o
   ```
   If this fails, a warning is issued.

5. **Defines a function `cc_test_shared()`** which:
   - Attempts to link `conftest.o` into a shared library using a specified flag
   - Appends the linker wrapper and sets `soname=libtest.so.0`
6. **Tests the following flags**, in order:
   - `-shared`
   - `-qmkshrobj`
   - `-dynamic`

7. **If successful**, sets:
   - `CC_BUILD_SHARED` to the working flag
   - `AC_SUBST([CC_BUILD_SHARED])`
   - Also defines Automake conditional: `CC_AUTOBUILD_DYNAMIC_LIBS`

8. **If no flag works**, sets:
   - `ax_cc_build_shared=no`
   - Emits a warning that the compiler cannot build shared libraries

9. Cleans up all temporary test files

---

## Output Variables

| Variable               | Description                                                    |
|------------------------|----------------------------------------------------------------|
| `CC_BUILD_SHARED`      | Flag to build shared libraries with the C compiler             |
| `CC_AUTOBUILD_DYNAMIC_LIBS` | Automake conditional: true if shared builds are possible |

---

## Notes

- This macro complements `AX_FC_BUILD_SHARED` for mixed-language builds.
- Often used with `AX_DYNAMIC_LIBRARIES` and `libtool`.
- Silent failure fallback allows optional shared library support.

---

## Example

In your `configure.ac`:
```m4
AX_FLAG_PIC
AX_CC_BUILD_SHARED
```

In your `Makefile.am`:
```make
if CC_AUTOBUILD_DYNAMIC_LIBS
  libfoo_so_SOURCES = foo.c
  libfoo_so_LDFLAGS = $(CC_BUILD_SHARED)
endif
```
