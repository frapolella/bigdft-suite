# ABI_PROG_FC

**Defined in**: `fortran.m4`  
**Macro Type**: `AC_DEFUN`

## Purpose

This macro detects the type and version of the Fortran compiler being used, and normalizes the information for downstream use in build configuration. It determines whether compiler-specific flags or wrappers are required, and checks compiler behavior with respect to exit and flush semantics.

---

## Behavior

1. Initializes the following variables if not already set:
   - `fc_type="UNKNOWN"`
   - `fc_version="UNKNOWN"`
   - `fc_wrap="no"` (whether the compiler requires special wrappers)

2. Probes the type of Fortran compiler in use. The macros are checked in the following order:
   - `_ABI_CHECK_FC_G95`
   - `_ABI_CHECK_FC_GCC` (gfortran)
   - `_ABI_CHECK_FC_INTEL` (ifort)
   - `_ABI_CHECK_FC_PATHSCALE`
   - `_ABI_CHECK_FC_PGI`
   - `_ABI_CHECK_FC_COMPAQ`
   - `_ABI_CHECK_FC_ABSOFT`
   - `_ABI_CHECK_FC_MIPSPRO`
   - `_ABI_CHECK_FC_OPEN64`
   - `_ABI_CHECK_FC_FUJITSU`
   - `_ABI_CHECK_FC_SUN`
   - `_ABI_CHECK_FC_HITACHI`
   - `_ABI_CHECK_FC_IBM` (always last)

   Each `_ABI_CHECK_*` macro examines the `FC` variable and if it recognizes the compiler, it sets `fc_type` and `fc_version`.

3. If no match is found, defaults are applied:
   - `fc_type="generic"`
   - `fc_version="0.0"`

4. The version is normalized to a major.minor format using:
   ```sh
   fc_version = `echo ${fc_version} | cut -d. -f1-2`
   ```

5. Displays the result using `AC_MSG_RESULT`.

6. Substitutes the detected variables into Makefiles:
   - `fc_type`, `fc_version`, `fc_wrap`

7. Additional compiler feature checks:
   - `_ABI_CHECK_FC_EXIT`: checks behavior of `stop` or `exit` in the compiler
   - `_ABI_CHECK_FC_FLUSH`: checks whether the compiler supports the Fortran `FLUSH` statement

---

## Output Variables

| Variable     | Description                                           |
|--------------|-------------------------------------------------------|
| `fc_type`    | Detected Fortran compiler type (e.g., `gfortran`, `intel`) |
| `fc_version` | Major.minor version of the detected compiler          |
| `fc_wrap`    | "yes" if special wrapping or flags are needed         |

---

## Notes on Internal Checks

Each `_ABI_CHECK_FC_*` macro:
- Uses `FC` to identify specific compiler signatures (e.g., calling `$FC --version`)
- Sets `fc_type` and `fc_version` if matched

Examples:
- `_ABI_CHECK_FC_GCC` detects `gfortran` and parses version like `10.3.0`
- `_ABI_CHECK_FC_INTEL` detects `ifort` and sets `fc_type=intel`, e.g., `fc_version=2021.4`

---

## Usage

Typically invoked early in `configure.ac` to allow conditional behavior based on compiler characteristics:
```m4
ABI_PROG_FC
AM_CONDITIONAL([IFORT_WORKAROUND], [test "$fc_type" = "intel"])
```

---

## Dependencies

- Requires that `FC` (Fortran compiler variable) be set
- Uses standard shell tools (`cut`, `echo`)

