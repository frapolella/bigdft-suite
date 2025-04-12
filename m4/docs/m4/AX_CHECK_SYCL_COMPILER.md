# AX_CHECK_SYCL_COMPILER

**Defined in**: `backends.m4`  
**Macro Type**: `AC_DEFUN`

## Purpose

This macro detects whether the C++ compiler supports SYCL (an abstraction layer for heterogeneous programming) by checking for the presence of `sycl::queue`. If detected, it sets appropriate flags and configuration variables to enable SYCL-based features.

---

## Behavior

### Configuration Option

- `--with-sycl-flags`  
  Optional. Specifies extra compiler flags required for SYCL compilation.  
  Default: `-fsycl -fsycl-device-code-split=per_kernel`

---

## Detection Logic

1. Switches to C++ language with `AC_LANG_PUSH([C++])`

2. Accepts optional user-provided SYCL flags via `--with-sycl-flags`, stores them in `user_sycl_flags`

3. Temporarily appends those flags to `CPPFLAGS`

4. Attempts to compile the following test program:
   ```cpp
   #if __has_include(<sycl/sycl.hpp>)
     #include <sycl/sycl.hpp>
   #else
     #include <CL/sycl.hpp>
   #endif
   void test_sycl() {
     sycl::queue q;
   }

   int main() {
     test_sycl();
     return 0;
   }
   ```

5. If compilation succeeds:
   - Defines `HAVE_SYCL_COMPILER`
   - Sets:
     ```sh
     SYCL_FLAGS = $user_sycl_flags
     SYCL_AVAILABLE = yes
     ```

6. If compilation fails:
   - Issues a warning
   - Sets:
     ```sh
     SYCL_FLAGS = ""
     SYCL_AVAILABLE = no
     ```

7. Substitutes the `SYCL_FLAGS` variable for use in Makefiles

8. Defines the Automake conditional:
   ```m4
   AM_CONDITIONAL([HAVE_SYCL], [test x"$SYCL_AVAILABLE" = x"yes"])
   ```

9. Restores `CPPFLAGS` and pops the C++ language context

---

## Output Variables

| Variable         | Description                               |
|------------------|-------------------------------------------|
| `SYCL_FLAGS`     | C++ compiler flags for enabling SYCL      |
| `SYCL_AVAILABLE` | Internal flag set to "yes" or "no"        |
| `HAVE_SYCL`      | Automake conditional for conditional builds |

---

## Notes

- Supports both DPC++-style `#include <sycl/sycl.hpp>` and older `#include <CL/sycl.hpp>` forms
- Does not verify runtime support or driver compatibility
- Meant to be used as a prerequisite for backends that depend on SYCL (e.g. dbfft, onemath)

---

## Example

```m4
AX_CHECK_SYCL_COMPILER
```

In your `Makefile.am`:

```make
if HAVE_SYCL
  AM_CXXFLAGS += $(SYCL_FLAGS)
endif
```
