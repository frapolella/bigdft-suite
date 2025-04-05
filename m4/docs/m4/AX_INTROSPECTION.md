# AX_INTROSPECTION

**Defined in**: `introspection.m4`  
**Macro Type**: Inline AC configuration block

## Purpose

This macro detects and configures support for GObject Introspection and related libraries (GLib, GObject, GIO). It prepares build variables and conditionals for creating introspection data (e.g., `.gir`, `.typelib` files) for language bindings.

---

## Behavior

### Syntax

```m4
AX_INTROSPECTION
```

---

## Configuration Flags

- `--with-gobject[=yes|no]`  
  Controls whether GObject bindings and introspection should be built. Default: `no`

---

## Steps

1. Reads user input from `--with-gobject`
   - If not provided, sets `ax_have_glib="no"`
   - If set to `"yes"`:
     - Uses `pkg-config` to check for:
       - `glib-2.0`
       - `gobject-2.0`
       - `gthread-2.0`
       - `gio-2.0 >= 2.22`
     - If GLib is found:
       - Then checks for:
         - `gobject-introspection-1.0 >= 0.9`
         - Sets `ax_have_introspection=yes` if successful

2. If introspection is available:
   - Sets default installation paths:
     - `girdir = $datadir/gir-1.0`
     - `typelibsdir = $libdir/girepository-1.0`
   - Substitutes scanner/compiler tools:
     - `G_IR_SCANNER`
     - `G_IR_COMPILER`
   - Checks for Python headers (via `AM_CHECK_PYTHON_HEADERS`)
   - Defines `HAVE_PYTHON` if Python headers are found
   - Sets `PYTHON_LIBS = $(python-config --libs)`

3. Defines CPP macros and Make conditionals:
   - `HAVE_GLIB`: if GLib is available
   - `HAVE_PYTHON`: if Python is available
   - `WITH_GOBJECT_INTROSPECTION`: if introspection is available
   - Substitutes `GLIB_TRUE`, `GLIB_FALSE` and their end markers to wrap code sections in Makefiles

---

## Output Variables

| Variable              | Description                                                |
|-----------------------|------------------------------------------------------------|
| `girdir`              | Directory where `.gir` files will be installed              |
| `typelibsdir`         | Directory where `.typelib` files will be installed          |
| `G_IR_SCANNER`        | Full path to `g-ir-scanner`                                 |
| `G_IR_COMPILER`       | Full path to `g-ir-compiler`                                |
| `PYTHON_LIBS`         | Linker flags for embedding Python with introspection        |
| `GLIB_TRUE/FALSE`     | Used in `Makefile.am` conditionals                          |

---

## Automake Conditionals

| Conditional                  | Meaning                                       |
|-----------------------------|-----------------------------------------------|
| `HAVE_GLIB`                 | True if GLib is available                     |
| `WITH_GOBJECT_INTROSPECTION`| True if introspection is available            |

---

## Notes

- Depends heavily on `pkg-config` availability and GLib toolchain
- Typically used when building shared object libraries with language bindings
- Requires Python development headers for Python GI plug-in support

---

## Example

In `configure.ac`:

```m4
AX_INTROSPECTION
```

In `Makefile.am`:

```make
if WITH_GOBJECT_INTROSPECTION
  GIR_OUTPUT = mylib-1.0.gir
endif
```

In shell:

```sh
./configure --with-gobject
```
