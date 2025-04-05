# AX_DOC

**Defined in**: `doc.m4`  
**Macro Type**: `AC_DEFUN` (inline check logic)

## Purpose

This macro checks for the presence of the Doxygen tool and enables the conditional generation of developer documentation when requested.

---

## Behavior

1. Checks for the Doxygen executable using:
   ```m4
   AC_CHECK_PROG(ac_have_doxygen, [doxygen], [yes], [no])
   ```

2. Defines an Automake conditional:
   ```m4
   AM_CONDITIONAL(BUILD_DEVDOC, test x"$ac_have_doxygen" = x"yes" -a x"$ac_devel_doc" = x"yes")
   ```
   which evaluates to `true` only if:
   - Doxygen is available
   - The shell variable `ac_devel_doc` is set to `yes` (can be set manually)

3. Substitutes the `docdir` variable using:
   ```m4
   AC_SUBST(docdir)
   ```
   which typically defaults to `${prefix}/share/doc/${PACKAGE}`

---

## Output Variables

| Variable       | Description                                          |
|----------------|------------------------------------------------------|
| `docdir`       | Directory where documentation will be installed      |
| `BUILD_DEVDOC` | Automake conditional used to toggle Doxygen doc build |

---

## Notes

- This macro does not define a configure option by itself.
- To enable documentation generation, users typically export:
  ```sh
  ac_devel_doc=yes
  ```

---

## Example

In `configure.ac`:

```m4
AX_DOC
```

In `Makefile.am`:

```make
if BUILD_DEVDOC
doc_DATA = doxygen-output/*.html
endif
```

In shell:
```sh
export ac_devel_doc=yes
./configure
make
```
