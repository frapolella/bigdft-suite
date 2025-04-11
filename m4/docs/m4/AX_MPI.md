# AX_MPI

**Defined in**: `mpi.m4`  
**Macro Type**: `AC_DEFUN`

## Purpose

This macro configures support for MPI (Message Passing Interface) in a Fortran project. It detects compiler capabilities, validates linkage with MPI libraries, and optionally enables MPI-2 and MPI-3 features. It allows full customization of MPI paths and libraries.

---

## Arguments

- `--disable-mpi`: Disable MPI support (enabled by default)
- `--with-mpi-include=FLAGS`: Provide MPI compiler flags (e.g. `-I/usr/include/mpich`)
- `--with-mpi-ldflags=FLAGS`: Provide additional MPI linker paths (e.g. `-L/usr/lib`)
- `--with-mpi-libs=LIBS`: MPI libraries to link with (e.g. `-lmpi`)
- `--with-mpi2`: Enable or disable MPI 2 features (default: auto-detect)
- `--with-mpi3`: Enable or disable MPI 3 features (default: auto-detect)

---

## Behavior

1. **Language and Compiler Setup**:
   - Switches to Fortran
   - Requires `AC_PROG_FC` for Fortran compiler

2. **MPI Detection**:
   - Enabled by default unless `--disable-mpi` is specified
   - Reads include, LDFLAGS, and libraries from user options
   - Sets internal variables and updates `FCFLAGS`, `LDFLAGS`, and `LIBS`

3. **Basic Test**:
   - Tries to compile a minimal Fortran program using `mpif.h` and `MPI_INIT`

4. **If MPI is Found**:
   - Saves MPI_LIBS, MPI_INCLUDE, and MPI_LDFLAGS
   - Tests `MPI_INIT_THREAD` support (threads-safe initialization)
     - Defines `HAVE_MPI_INIT_THREAD` if successful
   - Tests for MPI 2 features:
     - `MPI_IN_PLACE`, `MPI_ACCUMULATE`
     - Defines `HAVE_MPI2` if successful
   - Tests for MPI 3 features:
     - `MPI_IALLREDUCE`, `MPI_IALLTOALLV`
     - Enables `HAVE_MPI3` Automake conditional if detected

5. **If MPI Not Found**:
   - Emits warning
   - Resets variables: `MPI_LIBS`, `MPI_INCLUDE`, `MPI_LDFLAGS`
   - If MPI was explicitly requested (`poi_mpi_req="yes"`), configuration fails

6. Restores original flags after testing

---

## Output Variables

| Variable         | Description                                       |
|------------------|---------------------------------------------------|
| `MPI_LIBS`       | MPI libraries to link with (e.g., `-lmpi`)        |
| `MPI_INCLUDE`    | Compiler flags for MPI header location            |
| `MPI_LDFLAGS`    | Additional linker paths for MPI                   |

## Automake Conditionals

| Conditional   | Description                            |
|---------------|----------------------------------------|
| `USE_MPI`     | Defined if MPI is enabled              |
| `HAVE_MPI3`   | Defined if MPI 3 features were detected |

---

## Notes

- The macro detects and adapts to several levels of MPI functionality (basic, thread-safe, MPI-2, MPI-3).
- If MPI is required and not found, configuration fails.
- Detection is performed using link-time tests rather than runtime execution (due to launcher issues).
- Compatible with both vendor and open-source MPI implementations.

