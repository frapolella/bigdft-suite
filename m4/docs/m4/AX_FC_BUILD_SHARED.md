# AX_FC_BUILD_SHARED

**Defined in**: `dynlib.m4`  
**Macro Type**: `AC_DEFUN`

## Purpose

This macro detects whether the Fortran compiler can build shared libraries and determines the correct flag to do so. It ensures compatibility with different compiler toolchains when building `.so` shared objects.

---

## Behavior

1. **Requires**:
   - `AX_FLAG_PIC` to provide a position-independent code flag for the compiler
2. **Switches to** Fortran language (`AC_LANG_PUSH(Fortran)`)
3. **Generates** a test file `conftest.f90` with a basic subroutine:
   ```fortran
   subroutine test()
     implicit none
     write(*,*) "test"
   end subroutine test
   ```

4. **Compiles the subroutine** with `$FC $FCFLAGS $ax_fc_pic`
   - If it fails, it warns the user but continues testing

5. **Defines a shell function `f90_test_shared()`** that attempts to create a shared library using:
   - `$FC $FCFLAGS <FLAG> ${ax_fc_linker_wl}-soname=libtest.so.0 -o libtest.so.0.0.0 conftest.o`

6. **Tests the following flags**, in order:
   - `-shared`
   - `-qmkshrobj`
   - `-dynamic`

7. **If one works**:
   - Defines `FC_BUILD_SHARED` with that flag
   - Substitutes it via `AC_SUBST`
   - Prints result via `AC_MSG_RESULT`

8. **If none work**:
   - Sets `ax_fc_build_shared=no`
   - Warns that Fortran cannot build shared libraries

9. **Cleans up** object files and temporary shared library

10. **Defines Automake conditional**:
    - `FC_AUTOBUILD_DYNAMIC_LIBS` — active if shared library building is possible

---

## Output Variables

| Variable             | Description                                           |
|----------------------|-------------------------------------------------------|
| `FC_BUILD_SHARED`    | Flag to pass to the Fortran compiler for `.so` builds |
| `FC_AUTOBUILD_DYNAMIC_LIBS` | Automake conditional — true if shared builds work |

---

## Notes

- This macro is compiler-agnostic and portable.
- Must be run after `AX_FLAG_PIC` for PIC flags and linker wrappers.
- It does not error out if shared builds fail — fallback is "no".
- Can be used in combination with `libtool` or custom shared object rules.

---

## Example

In your `configure.ac`:
```m4
AX_FLAG_PIC
AX_FC_BUILD_SHARED
```

In your `Makefile.am`:
```make
if FC_AUTOBUILD_DYNAMIC_LIBS
  libfoo_so_SOURCES = foo.f90
  libfoo_so_LDFLAGS = $(FC_BUILD_SHARED)
endif
```
