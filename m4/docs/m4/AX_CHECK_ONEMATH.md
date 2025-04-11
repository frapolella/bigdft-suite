# AX_CHECK_ONEMATH

**Defined in**: `backends.m4`  
**Macro Type**: `AC_DEFUN`

## Purpose

This macro detects the availability of the OneAPI Math Kernel Library (onemath) for SYCL-based applications. It verifies the presence of the DFT header and linkable function (e.g., `dft::compute_forward`) to enable oneMKL-based computations.

---

## Dependencies

- Requires `AX_CHECK_SYCL_COMPILER` to verify SYCL availability

---

## Configuration Options

- `--with-onemath-incs=PATH`  
  Path to onemath (oneMKL) SYCL C++ headers  
  Sets: `-I$withval` in compiler flags

- `--with-onemath-libs=FLAGS`  
  Linker flags for the onemath library  
  Default: `-lmkl_sycl -lsycl`

---

## Detection Logic

1. Requires SYCL support via `AX_CHECK_SYCL_COMPILER`

2. If SYCL is unavailable:
   - Outputs warning and sets:
     ```sh
     ONEMATH_FLAGS=""
     ONEMATH_LIBS=""
     ONEMATH_AVAILABLE="no"
     ```

3. If SYCL is available:
   - Uses `AC_LANG_PUSH([C++])` to switch to C++ context
   - Reads user-specified `--with-onemath-incs` and `--with-onemath-libs` options

4. Sets temporary build flags using user input

5. Tests whether the onemath DFT interface can be compiled and linked:
   ```cpp
   #include <oneapi/mkl.hpp>
   #include <oneapi/mkl/dft.hpp>
   int main() {
     sycl::queue q;
     std::int64_t N = 32;
     oneapi::mkl::dft::descriptor<oneapi::mkl::dft::precision::single,
                                  oneapi::mkl::dft::domain::real> desc(N);
     desc.commit(q);
     float* x = nullptr;
     oneapi::mkl::dft::compute_forward(desc, x);
     return 0;
   }
   ```

6. If compilation/linking succeeds:
   - Sets:
     ```sh
     ONEMATH_FLAGS = $user_onemath_flags
     ONEMATH_LIBS = $user_onemath_libs
     ONEMATH_AVAILABLE = yes
     ```

7. If compilation fails:
   - Clears variables and sets `ONEMATH_AVAILABLE=no`

8. Restores `CXXFLAGS` and `LIBS`, pops language context

9. Defines Automake conditional:
   ```m4
   AM_CONDITIONAL([HAVE_ONEMATH], [test x"$ONEMATH_AVAILABLE" = x"yes"])
   ```

---

## Output Variables

| Variable           | Description                                       |
|--------------------|---------------------------------------------------|
| `ONEMATH_FLAGS`    | C++ compiler flags to locate onemath headers      |
| `ONEMATH_LIBS`     | Linker flags for onemath libraries                |
| `ONEMATH_AVAILABLE`| Whether onemath is available (`yes` or `no`)     |
| `HAVE_ONEMATH`     | Automake conditional for conditional compilation  |

---

## Notes

- SYCL is a prerequisite — no detection is attempted if not available
- Assumes presence of oneMKL libraries with SYCL backend
- Helpful for enabling runtime features like FFT, DFT, or BLAS on SYCL-enabled devices

---

## Example

In `configure.ac`:
```m4
AX_CHECK_ONEMATH
```

In `Makefile.am`:
```make
if HAVE_ONEMATH
  AM_CXXFLAGS += $(ONEMATH_FLAGS)
  LDADD += $(ONEMATH_LIBS)
endif
```

Configure usage:
```sh
./configure --with-onemath-incs=/opt/oneapi/include --with-onemath-libs="-L/opt/oneapi/lib -lmkl_sycl -lsycl"
```
