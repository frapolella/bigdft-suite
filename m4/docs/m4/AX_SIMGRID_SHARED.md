# AX_SIMGRID_SHARED

**Defined in**: `defs.m4`  
**Macro Type**: Inline AC configuration block

## Purpose

This macro enables optional support for SimGrid's shared memory allocators. These allocators can be used to optimize memory management in parallel or distributed programs by replacing standard allocations with SimGrid’s shared ones for buffers explicitly marked.

---

## Behavior

### Syntax

```m4
AX_SIMGRID_SHARED
```

---

## Configuration Flags

- `--enable-simgrid-shared[=yes|no]`  
  Enables or disables the use of SimGrid’s shared allocators. Default: `no`

---

## Steps

1. Requires the Fortran RPATH support macro `AX_FC_RPATH`.

2. Parses `--enable-simgrid-shared`:
   - If not provided, defaults to `"no"`

3. Reports the user's choice using `AC_MSG_CHECKING` and `AC_MSG_RESULT`.

4. If enabled (`--enable-simgrid-shared=yes`):
   - Defines the preprocessor macro:
     ```c
     #define HAVE_SIMGRID_SHARED_ALLOCS 1
     ```
   - Sets the Automake conditional:
     ```make
     USE_SIMGRID_SHARED_ALLOCS = yes
     ```

---

## Output Variables

| Variable                      | Description                                    |
|-------------------------------|------------------------------------------------|
| `USE_SIMGRID_SHARED_ALLOCS`  | Automake conditional: set if shared allocators are enabled |
| `HAVE_SIMGRID_SHARED_ALLOCS` | Preprocessor macro: defined if shared allocators are enabled |

---

## Notes

- The macro only toggles support; actual usage requires the SimGrid library and buffer annotations in the code.
- Can be used to optimize memory management in MPI-based applications using SimGrid.
- Depends on prior initialization of RPATH settings (via `AX_FC_RPATH`).

---

## Example

In `configure.ac`:

```m4
AX_SIMGRID_SHARED
```

In `Makefile.am`:

```make
if USE_SIMGRID_SHARED_ALLOCS
  AM_CPPFLAGS += -DUSE_SIMGRID_SHARED
endif
```

To enable during configuration:

```sh
./configure --enable-simgrid-shared
```
