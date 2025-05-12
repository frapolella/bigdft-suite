# AX_ALBORZ

**Defined in**: `alborz.m4`  
**Macro Type**: Inline AC logic (no AC_DEFUN wrapper)

## Purpose

This macro checks for the presence of the Alborz library by testing a user-provided path to its installation. If found, it configures linker flags accordingly and defines a conditional for use in Automake.

---

## Behavior

### Configuration Flag

```sh
--with-alborz=/path/to/alborz/
```

- The path should be a raw directory path — do not prefix with `-L`.

---

## Detection Logic

1. Uses `AC_ARG_WITH` to retrieve the user-provided Alborz installation directory:
   ```m4
   AC_ARG_WITH(alborz, AS_HELP_STRING([...]), ac_alborz_dir=$withval, ac_alborz_dir=)
   ```

2. If `ac_alborz_dir` is set:
   - Sets:
     ```m4
     LIB_ALBORZ_LIBS = $ac_alborz_dir
     ```
   - Marks the library as found:
     ```m4
     ax_have_alborz = "yes"
     ```

3. Defines Automake conditional:
   ```m4
   AM_CONDITIONAL(HAVE_ALBORZ, test $ax_have_alborz = "yes")
   ```

---

## Output Variables

| Variable          | Description                                             |
|-------------------|---------------------------------------------------------|
| `LIB_ALBORZ_LIBS` | Linker path to Alborz library as provided by the user   |
| `HAVE_ALBORZ`     | Automake conditional for building with Alborz support   |

---

## Notes

- The macro does not validate the path or test for headers/libraries inside it.
- The value passed to `--with-alborz` must point to the actual library directory.
- It is up to the build system to correctly use `LIB_ALBORZ_LIBS` in link commands.

---

## Example

In `configure.ac`:
```m4
AX_ALBORZ
```

In `Makefile.am`:
```make
if HAVE_ALBORZ
  LDADD += $(LIB_ALBORZ_LIBS)
endif
```

To enable:
```sh
./configure --with-alborz=/opt/alborz/lib
```
