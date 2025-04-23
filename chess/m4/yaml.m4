# -*- Autoconf -*-
#
# Copyright (c) 2014 BigDFT Group (Damien Caliste)
# All rights reserved.
#
# This file is part of the BigDFT software package. For license information,
# please see the COPYING file in the top-level directory of the BigDFT source
# distribution.
#

AC_DEFUN([AX_YAML],
[dnl C-level YAML support.
  AC_ARG_WITH([yaml-path],
              AS_HELP_STRING([--with-yaml-path], [give a path to find libyaml.]),
              [ax_yaml_path=$withval])

  CPPFLAGS_SVG="$CPPFLAGS"

  if test x"$ax_yaml_path" != x"" ; then
     CPPFLAGS="$CPPFLAGS -I$ax_yaml_path/include"
  fi

  AC_LANG_PUSH(C)
  AC_CHECK_HEADER([yaml.h],
                  [ax_have_yaml="yes"],
                  [ax_have_yaml="no"])
  if test x"$ax_have_yaml" = x"yes"; then
     if test x"$ax_yaml_path" != x"" ; then
        LIB_YAML_CFLAGS="-I$ax_yaml_path/include"
     fi
  else
     AC_MSG_ERROR([libyaml is not available, install YAML and provide path --with-yaml-path.])
  fi
  CPPFLAGS="$CPPFLAGS_SVG"

  LDFLAGS_SVG="$LDFLAGS"
  LDFLAGS="$LDFLAGS -L$ax_yaml_path/lib"
  AC_CHECK_LIB([yaml], [yaml_parser_parse],
               [ax_have_yaml=yes], [ax_have_yaml=no])
  if test x"$ax_have_yaml" = x"yes"; then
     if test x"$ax_yaml_path" != x"/usr" ; then
        LIB_YAML_LIBS="-L$ax_yaml_path/lib "
     fi
     LIB_YAML_LIBS=$LIB_YAML_LIBS"-lyaml"
  else
     AC_MSG_ERROR([libyaml is not available, install YAML and provide path --with-yaml-path.])
  fi
  AC_LANG_POP(C)
  LDFLAGS="$LDFLAGS_SVG"

  AC_SUBST(LIB_YAML_CFLAGS)
  AC_SUBST(LIB_YAML_LIBS)
])

AC_DEFUN([AX_PYYAML],
[dnl Test for libXC
  dnl Python itself (set to ":" if not present).
  AC_REQUIRE([AM_PATH_PYTHON])
  #AC_MSG_NOTICE([PYTHON: "$PYTHON", PYTHON_VERSION: "$PYTHON_VERSION", PYTHON_PREFIX: "$PYTHON_PREFIX",
  #                pythondir: $pythondir, PYTHON_PLATFORM: "$PYTHON_PLATFORM", pyexecdir: $pyexecdir])
  AC_ARG_WITH([pyyaml-path],
              AS_HELP_STRING([--with-pyyaml-path], [give a path to find YAML python module.]),
              [AX_PYYAML_PATH=$withval], [AX_PYYAML_PATH=$pythondir])
  ax_have_pyyaml="no"
  ax_have_yaml_cloader="no"
  if test "$PYTHON" != ":" ; then
    topath=$(echo $AX_PYYAML_PATH | sed  s,\$\{PYTHON_PREFIX\},${prefix},g)
    AC_MSG_CHECKING([for PyYAML and CLoader from: "$topath"])
   cat > pytest << EOF
from sys import path
try:

  import yaml

  try:
    l = yaml.CLoader
    print ("0")
  except:
    print ("2")
except:
  print (path)
EOF
    eval=$(PYTHONPATH=$topath $PYTHON pytest)
    case "$eval" in
      "0")
        AC_MSG_RESULT([found in yaml path ($AX_PYYAML_PATH)])
        ax_have_pyyaml="yes"
        ax_have_yaml_cloader="yes"
        ;;
      "2")
        AC_MSG_RESULT([no])
        AC_MSG_WARN([CLoader not available, check that the PyYAML python module was linked with the C-level YAML implementation.])
        ax_have_pyyaml="yes"
        ax_have_yaml_cloader="no"
        ;;
      *)
        AC_MSG_RESULT([no ($eval), trying with normal pythonpath])
        eval2=$(PYTHONPATH=$PYTHONPATH $PYTHON pytest)
        case "$eval2" in
          "0")
            AC_MSG_RESULT([found in python path ($PYTHONPATH)])
            ax_have_pyyaml="yes"
            ax_have_yaml_cloader="yes"
            ;;
          "2")
            AC_MSG_RESULT([no])
            AC_MSG_WARN([CLoader not available in pythonpath, check that the PyYAML python module was linked with the C-level YAML implementation.])
            ax_have_pyyaml="yes"
            ax_have_yaml_cloader="no"
            ;;
          *)
            AC_MSG_RESULT([no ($eval2)])
            eval=$(PYTHONPATH=$PYTHONPATH $PYTHON pytest)
            AC_MSG_WARN([PyYAML not available, use --with-pyyaml-path or update PYTOHNPATH to specify the module location.])
            ax_have_pyyaml="no"
            ax_have_yaml_cloader="no"
            ;;
        esac
        AC_MSG_WARN([PyYAML not available, use --with-pyyaml-path to specify the module location.])
        ax_have_pyyaml="no"
        ax_have_yaml_cloader="no"
        ;;
    esac
    rm -f pytest
  fi
  AM_CONDITIONAL(HAVE_PYYAML, test x"$ax_have_pyyaml" = x"yes")
  AM_CONDITIONAL(HAVE_YAML_CLOADER, test x"$ax_have_yaml_cloader" = x"yes")
  AC_SUBST(AX_PYYAML_PATH)
])
