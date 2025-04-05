# AX_FLAG_PIC

**Defined in**: `pic.m4`  
**Macro Type**: `AC_DEFUN`

## Purpose

This macro determines the appropriate compiler flag(s) for generating position-independent code (PIC), which is necessary when building shared libraries. It supports both Fortran and C/C++ compilers and tailors the result based on detected compiler types.

---

## Behavior

### General Flow

1. For both `FC` (Fortran compiler) and `CC` (C compiler):
   - Extract the compiler's name (via `--version` or `-V`)
   - Lookup platform-specific default PIC options for the compiler:
     - e.g., `-fPIC`, `-KPIC`, `-qpic`, `-PIC`, etc.
   - Try to compile a small source file using each candidate PIC flag
   - Select the first one that succeeds

2. Substitutes detected flags into `Makefile` variables:
   - `FC_PIC_FLAG` for Fortran
   - `CC_PIC_FLAG` for C

3. Also stores linker wrappers and RPATH conventions:
   - `ax_fc_linker_wl`, `ax_cc_linker_wl`
   - `ax_fc_linker_rpath`, `ax_cc_linker_rpath`

---

## Output Variables

| Variable            | Description                                                        |
|---------------------|--------------------------------------------------------------------|
| `FC_PIC_FLAG`       | Flag for Fortran compiler to enable position-independent code      |
| `CC_PIC_FLAG`       | Flag for C compiler to enable position-independent code            |
| `ax_fc_linker_wl`   | Fortran linker wrapper prefix (`-Wl,`)                             |
| `ax_cc_linker_wl`   | C linker wrapper prefix                                            |
| `ax_fc_linker_rpath`| RPATH option for Fortran linker                                    |
| `ax_cc_linker_rpath`| RPATH option for C linker                                          |

---

## Supported Compilers (Examples)

| Compiler            | PIC Flag     | Notes                    |
|---------------------|--------------|--------------------------|
| gcc / gfortran      | `-fPIC`      | Standard GNU toolchain   |
| icc / ifort         | `-fPIC`      | Intel compilers          |
| pgcc / pgfortran    | `-fpic`      | Portland Group           |
| xlf                 | `-qpic`      | IBM XL Fortran           |
| Sun Fortran         | `-KPIC`      | Legacy Sun compilers     |
| lf95                | `--shared`   | Lahey Fortran            |
| nagfor              | `-PIC`       | NAG Fortran              |

---

## Notes

- It detects compiler identity using version output, then tries multiple PIC options.
- Falls back to a "failsafe" compiler with broad options if no ID match is found.
- Fully portable across most known UNIX and HPC Fortran/C compiler families.
- Uses `AC_COMPILE_IFELSE` to test success of compilation with each flag.

---

## Example Usage

```m4
AX_FLAG_PIC
```

In your `Makefile.am`:
```make
AM_CFLAGS = $(CC_PIC_FLAG)
AM_FCFLAGS = $(FC_PIC_FLAG)
```

This ensures your code is compiled as position-independent where needed for shared libraries.
