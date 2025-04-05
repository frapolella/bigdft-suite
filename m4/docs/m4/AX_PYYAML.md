# AX_PYYAML

**Defined in**: `yaml.m4`  
**Macro Type**: `AC_DEFUN`

## Purpose

This macro detects whether the Python module `yaml` (typically provided by the PyYAML package) is available in the current Python environment. It is used to validate that Python scripts can safely import and use YAML parsing functionality.

---

## Behavior

1. Calls the macro:
   ```m4
   AM_CHECK_PYMOD(yaml,, [have_pyyaml=yes], [have_pyyaml=no])
   ```

2. If the `yaml` module can be imported in Python:
   - Sets `have_pyyaml=yes`

3. Otherwise:
   - Sets `have_pyyaml=no`
   - Displays a warning: "PyYAML module is not available"

4. Defines the Automake conditional:
   ```m4
   AM_CONDITIONAL([USE_PYYAML], [test "$have_pyyaml" = "yes"])
   ```

---

## Output Variables

| Variable       | Description                                           |
|----------------|-------------------------------------------------------|
| `have_pyyaml`  | `yes` if `import yaml` works in Python, otherwise `no` |
| `USE_PYYAML`   | Automake conditional enabled if `have_pyyaml` is `yes`|

---

## Notes

- This macro does not attempt to install PyYAML, only checks if it is already available.
- It depends on the AM_CHECK_PYMOD helper macro.
- Useful for enabling optional Python-based YAML parsing logic.

---

## Example

In `configure.ac`:
```m4
AX_PYYAML
```

In your `Makefile.am`:
```make
if USE_PYYAML
  bin_SCRIPTS += my_yaml_parser.py
endif
