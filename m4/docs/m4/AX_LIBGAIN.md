# AX_LIBGAIN

**Defined in**: `gain.m4`  
**Macro Type**: Inline AC logic (no AC_DEFUN wrapper)

## Purpose

This macro detects and configures the libGaIn library for electrostatic potential evaluation using Coulomb integrals. It validates both the Fortran module availability and the shared library linkability based on user-specified paths.

---

## Configuration Flags

- `--with-libgain-libs=<libdir>`  
  Path or flags to link libGaIn libraries (e.g., `-L/usr/lib -lGaIn`)

- `--with-libgain-incs=<incflags>`  
  Include path or compiler flags to locate libGaIn modules (e.g., `-I/usr/include`)

---

## Detection Logic

1. Reads input:
   - `ac_libgain_libdir`: path or flags from `--with-libgain-libs`
   - `ac_libgain_incdir`: path or flags from `--with-libgain-incs`

2. Uses `AC_LANG_PUSH(Fortran)` to switch to Fortran mode.

3. Checks whether libGaIn modules can be compiled:
   ```fortran
   program main
     implicit none
     double precision, external :: cc_coulomb_cc
     write(*,*) cc_coulomb_cc(1.d0, 0.d0, 0,0,0, 1.d0, 0.d0, 0,0,0)
   end program
   ```
   If successful with given `ac_libgain_incdir`, sets `withlibgainmod=yes`.

4. Tests for the presence of the GaIn library using:
   ```m4
   AC_CHECK_LIB(GaIn, cc_coulomb_cc, ..., ..., -L...)
   ```

5. If both tests pass:
   - Sets:
     ```m4
     LIB_GAIN_CFLAGS = $ac_libgain_incdir
     LIB_GAIN_LIBS = $ac_libgain_libdir
     ```

6. If any test fails:
   - Terminates configuration with an error message explaining how to provide paths.

7. Substitutes the variables for use in the build system:
   ```m4
   AC_SUBST(LIB_GAIN_CFLAGS)
   AC_SUBST(LIB_GAIN_LIBS)
   ```

---

## Output Variables

| Variable           | Description                                         |
|--------------------|-----------------------------------------------------|
| `LIB_GAIN_CFLAGS`  | Compiler flags for libGaIn modules                  |
| `LIB_GAIN_LIBS`    | Linker flags for libGaIn shared/static library      |

---

## Notes

- libGaIn must be compiled with a Fortran-compatible ABI and exported symbols.
- Both module compilation and linking must succeed.
- This macro does not auto-detect libGaIn: paths must be explicitly given.

---

## Example

In `configure.ac`:
```m4
AX_LIBGAIN
```

Call with:

```sh
./configure --with-libgain-incs="-I/usr/local/include" --with-libgain-libs="-L/usr/local/lib -lGaIn"
```

In `Makefile.am`:
```make
AM_FCFLAGS += $(LIB_GAIN_CFLAGS)
LDADD += $(LIB_GAIN_LIBS)
```
