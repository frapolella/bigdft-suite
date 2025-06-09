# AX_CHECK_DBFFT

**Defined in**: `backends.m4`  
**Macro Type**: `AC_DEFUN`

## Purpose

This macro detects the availability of the dbfft backend for FFTs on SYCL platforms. It checks for the appropriate headers and links and ensures SYCL support is enabled. If found, it enables build-time support for dbfft-based features.

---

## Dependencies

- Requires `AX_CHECK_SYCL_COMPILER` (must detect SYCL support first)

---

## Configuration Options

- `--with-dbfft-incs=PATH`  
  Path to dbfft and SYCL C++ headers (e.g., `/opt/dbfft/include`)

- `--with-dbfft-libs=FLAGS`  
  Linker flags for dbfft library  
  Default:
  ```
  -lOpenCL -lze_loader -locloc -lbbfft-sycl -lbbfft-base -lbbfft-level-zero -lbbfft-opencl -lclir
  ```

---

## Detection Logic

1. Requires SYCL support via `AX_CHECK_SYCL_COMPILER`
   - If not found, sets:
     ```sh
     DBFFT_AVAILABLE=no
     DBFFT_FLAGS=""
     DBFFT_LIBS=""
     ```

2. If SYCL is available:
   - Accepts optional include and link flags via `--with-dbfft-incs` and `--with-dbfft-libs`
   - Defaults are provided for common dbfft stacks

3. Temporarily appends user flags to `CXXFLAGS` and `LIBS`

4. Attempts to compile and link a minimal SYCL test program with dbfft plan creation:
   ```cpp
   #include <bbfft/backend.hpp>
   int main() {
     auto plan = bbfft::make_plan<float, 1>();
     return 0;
   }
   ```

5. If successful:
   - Sets:
     ```sh
     DBFFT_AVAILABLE=yes
     DBFFT_FLAGS=$user_dbfft_flags
     DBFFT_LIBS=$user_dbfft_libs
     ```

6. If failed:
   - Sets `DBFFT_AVAILABLE=no`, clears flags

7. Restores `CXXFLAGS` and `LIBS`

8. Defines Automake conditional:
   ```m4
   AM_CONDITIONAL([HAVE_DBFFT], [test x"$DBFFT_AVAILABLE" = x"yes"])
   ```

---

## Output Variables

| Variable         | Description                                            |
|------------------|--------------------------------------------------------|
| `DBFFT_FLAGS`    | Compiler flags to use dbfft headers                    |
| `DBFFT_LIBS`     | Linker flags to use dbfft libraries                    |
| `DBFFT_AVAILABLE`| Whether dbfft is available (`yes` or `no`)            |
| `HAVE_DBFFT`     | Automake conditional: true if dbfft is available      |

---

## Notes

- Will not work unless SYCL is detected and usable
- Assumes user has built dbfft with SYCL backends (e.g. OpenCL or Level Zero)
- Designed to enable optional support for SYCL-based FFT operations

---

## Example

In `configure.ac`:

```m4
AX_CHECK_DBFFT
```

In `Makefile.am`:

```make
if HAVE_DBFFT
  AM_CXXFLAGS += $(DBFFT_FLAGS)
  LDADD += $(DBFFT_LIBS)
endif
```
