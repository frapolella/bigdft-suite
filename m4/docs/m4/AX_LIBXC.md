# AX_LIBXC

**Defined in**: `libxc.m4`  
**Macro Type**: `AC_DEFUN`

## Purpose

This macro checks for the presence and usability of the LibXC library (a popular library for exchange-correlation functionals in density-functional theory). It validates both the Fortran module interface and the corresponding library symbols.

---

## Configuration Flags

- `--with-libxc-libs=<ldflags>`  
  Linker flags or library path (e.g., `-L/path/to/lib -lxcf90 -lxc`)

- `--with-libxc-incs=<fcflags>`  
  Compiler include flags or path for the Fortran modules (e.g., `-I/path/to/include`)

---

## Detection Logic

1. Enables Fortran language and requires a Fortran compiler:
   ```m4
   AC_LANG_PUSH(Fortran)
   AC_REQUIRE([AC_PROG_FC])
   ```

2. Checks if LibXC modules are usable by attempting to compile:
   ```fortran
   program main
     use xc_f90_types_m
     use libxc_funcs_m
     use xc_f90_lib_m
     write(*,*) XC_FAMILY_GGA
   end program
   ```
   If this compiles with the given `--with-libxc-incs`, sets `withlibxcmod=yes`.

3. Checks if the Fortran libraries are linkable:
   ```m4
   AC_CHECK_LIB(xcf90, xc_f90_lda_vxc, ..., ..., -lxc)
   ```
   This validates that both `-lxcf90` and `-lxc` are found and functional.

4. If both module and linker checks pass:
   - Sets:
     ```m4
     LIB_XC_CFLAGS = $ac_libxc_incdir
     LIB_XC_LIBS = $ac_libxc_libdir
     ```

5. If either test fails:
   - Fails with:
     ```sh
     libXC is not available, install libXC and provide paths --with-libxc-libs --with-libxc-incs.
     ```

6. Substitutes the variables into the build:
   ```m4
   AC_SUBST(LIB_XC_CFLAGS)
   AC_SUBST(LIB_XC_LIBS)
   ```

---

## Output Variables

| Variable         | Description                                    |
|------------------|------------------------------------------------|
| `LIB_XC_CFLAGS`  | Fortran compiler flags for LibXC modules       |
| `LIB_XC_LIBS`    | Linker flags for LibXC libraries               |

---

## Behavior Summary

- Fails explicitly if libxc modules or symbols cannot be used
- No fallback detection (e.g. via `pkg-config`) is active, although a commented attempt is visible
- Ensures that both the interface and implementation of libXC are available and compatible

---

## Example

In `configure.ac`:

```m4
AX_LIBXC
```

Run with:

```sh
./configure --with-libxc-incs="-I/usr/local/include" --with-libxc-libs="-L/usr/local/lib -lxcf90 -lxc"
```

In `Makefile.am`:

```make
AM_FCFLAGS += $(LIB_XC_CFLAGS)
LDADD += $(LIB_XC_LIBS)
```

---

## Notes

- Requires LibXC 2.x or later with working Fortran modules and shared/static libraries.
- Does not automatically fall back to `pkg-config`, but could be extended for that.
