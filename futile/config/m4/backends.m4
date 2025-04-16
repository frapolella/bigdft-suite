AC_DEFUN([AX_CHECK_SYCL_COMPILER],
[
  AC_LANG_PUSH([C++])

  AC_ARG_WITH([sycl-flags],
    [AS_HELP_STRING([--with-sycl-flags], [Additional flags for SYCL compilation (e.g., include and link flags)])],
    [user_sycl_flags="$withval"],
    [user_sycl_flags="-fsycl -fsycl-device-code-split=per_kernel"]
  )

  AC_ARG_WITH([sycl-targets],
    [AS_HELP_STRING([--with-sycl-targets], [Additional flags for SYCL targets (e.g., -fsycl-targets=..., -Xsycl-target-backend=...)])],
    [user_sycl_targets="$withval"],
    [user_sycl_targets=""]
    )

  save_CXXFLAGS="$CXXFLAGS"
  CXXFLAGS="$CXXFLAGS $user_sycl_flags $user_sycl_targets"

  AC_MSG_CHECKING([for SYCL compiler support via sycl::queue])
  AC_COMPILE_IFELSE(
    [AC_LANG_PROGRAM([[
#if __has_include(<sycl/sycl.hpp>)
  #include <sycl/sycl.hpp>
#else
  #include <CL/sycl.hpp>
#endif
void test_sycl() {
  sycl::queue q;
}
    ]], [[test_sycl();]])],
    [
      AC_MSG_RESULT([yes])
      AC_DEFINE([HAVE_SYCL_COMPILER], [1], [Define if a SYCL compiler is available])
      SYCL_FLAGS="$user_sycl_flags"
      SYCL_TARGETS="$user_sycl_targets"
      SYCL_AVAILABLE="yes"
    ],
    [
      AC_MSG_WARN([SYCL compiler not detected or sycl::queue test failed])
      SYCL_FLAGS=""
      SYCL_TARGETS=""
      SYCL_AVAILABLE="no"
    ]
  )

  AC_SUBST([SYCL_FLAGS])
  AC_SUBST([SYCL_TARGETS])
  AM_CONDITIONAL([HAVE_SYCL], [test x"$SYCL_AVAILABLE" = x"yes"])

  CXXFLAGS="$save_CXXFLAGS"
  AC_LANG_POP([C++])
])

AC_DEFUN([AX_CHECK_DBFFT],
[
  AC_REQUIRE([AX_CHECK_SYCL_COMPILER])
  if test x"$ax_sycl_compiler" = x"no" ; then
    AC_MSG_WARN([SYCL Compiler unavailable, dbfft support disabled])
    DBFFT_FLAGS=""
    DBFFT_LIBS=""
    DBFFT_AVAILABLE="no"
  else
    AC_LANG_PUSH([C++])

    AC_ARG_WITH([dbfft-incs],
      [AS_HELP_STRING([--with-dbfft-incs], [Path to dbfft and SYCL C++ headers (e.g., /path/to/dbfft/include)])],
      [user_dbfft_flags="-I$withval"],
      [user_dbfft_flags=""]
    )

    AC_ARG_WITH([dbfft-libs],
      [AS_HELP_STRING([--with-dbfft-libs], [Linker flags for dbfft (depending on dbfft stack)])],
      [user_dbfft_libs="$withval"],
      [user_dbfft_libs="-lOpenCL -lze_loader -locloc -lbbfft-sycl -lbbfft-base -lbbfft-level-zero -lbbfft-opencl -lclir"]
    )

    save_CXXFLAGS="$CXXFLAGS"
    save_LIBS="$LIBS"
    CXXFLAGS="$CXXFLAGS $user_dbfft_flags"
    LIBS="$user_dbfft_libs $LIBS"

    AC_MSG_CHECKING([for dbfft header and plan instantiation])
    AC_LINK_IFELSE(
      [AC_LANG_PROGRAM([[
#include <bbfft/plan.hpp>
#include <sycl/sycl.hpp>
#include <array>
      ]], [[
std::array<bbfft::plan<sycl::event>, 6> plan_;
      ]])],
      [
        AC_MSG_RESULT([yes])
        AC_DEFINE([HAVE_DBFFT], [1], [Define if dbfft is available])
        DBFFT_FLAGS="$user_dbfft_flags"
        DBFFT_LIBS="$user_dbfft_libs"
        DBFFT_AVAILABLE="yes"
      ],
      [
        AC_MSG_WARN([dbfft not detected or plan declaration failed])
        DBFFT_FLAGS=""
        DBFFT_LIBS=""
        DBFFT_AVAILABLE="no"
      ]
    )

    AC_SUBST([DBFFT_FLAGS])
    AC_SUBST([DBFFT_LIBS])
    AM_CONDITIONAL([HAVE_DBFFT], [test x"$DBFFT_AVAILABLE" = x"yes"])

    CXXFLAGS="$save_CXXFLAGS"
    LIBS="$save_LIBS"
    AC_LANG_POP([C++])
  fi
])

AC_DEFUN([AX_CHECK_ONEMATH],
[
  AC_REQUIRE([AX_CHECK_SYCL_COMPILER])
  if test x"$ax_sycl_compiler" = x"no" ; then
    AC_MSG_WARN([SYCL Compiler unavailable, onemath support disabled])
    ONEMATH_FLAGS=""
    ONEMATH_LIBS=""
    ONEMATH_AVAILABLE="no"
  else
    AC_LANG_PUSH([C++])

    save_CXXFLAGS="$CXXFLAGS"   
    CXXFLAGS="$CXXFLAGS $SYCL_FLAGS"

    AC_ARG_WITH([onemath-incs],
      [AS_HELP_STRING([--with-onemath-incs], [Path to onemath C++ headers (e.g., /path/to/oneapi/include)])],
      [user_onemath_flags="-I$withval"],
      [user_onemath_flags=""]
    )

    AC_ARG_WITH([onemath-ldflags],
      [AS_HELP_STRING([--with-onemath-ldflags], [Linker options for onemath library (e.g., -L/path/to/lib)])],
      [user_onemath_ldflags="$withval"],
      [user_onemath_ldflags=""]
    )

    AC_ARG_WITH([onemath-libs],
      [AS_HELP_STRING([--with-onemath-libs], [Library option for onemath library (e.g., -lonemath)])],
      [user_onemath_libs="$withval"],
      [user_onemath_libs="-lonemath"]
    )

    save_CXXFLAGS="$CXXFLAGS"
    save_LDFLAGS="$LDFLAGS"
    save_LIBS="$LIBS"
    CXXFLAGS="$CXXFLAGS $user_onemath_flags"
    LDFLAGS="$user_onemath_ldflags $LDFLAGS"
    LIBS="$user_onemath_libs $LIBS"

    AC_MSG_CHECKING([for onemath header and dft::compute_forward function])
    AC_LINK_IFELSE(
      [AC_LANG_PROGRAM([[
#include <sycl/sycl.hpp>
#include <oneapi/math.hpp>
#include <vector>
#include <cstdint>
      ]], [[
sycl::queue q;
std::int64_t n = 16;
oneapi::math::dft::descriptor<oneapi::math::dft::precision::SINGLE,
                             oneapi::math::dft::domain::REAL> desc(n);
desc.commit(q);
std::vector<float> data(n);
oneapi::math::dft::compute_forward(desc, data.data());
      ]])],
      [
        AC_MSG_RESULT([yes])
        AC_DEFINE([HAVE_ONEMATH], [1], [Define if onemath is available])
        ONEMATH_FLAGS="$user_onemath_flags"
        ONEMATH_LIBS="$user_onemath_libs"
        ONEMATH_LDFLAGS="$user_onemath_ldflags"
        ONEMATH_AVAILABLE="yes"
      ],
      [
        AC_MSG_WARN([onemath not detected or compute_forward failed])
        ONEMATH_FLAGS=""
        ONEMATH_LIBS=""
        ONEMATH_LDFLAGS=""
        ONEMATH_AVAILABLE="no"
      ]
    )

    AC_SUBST([ONEMATH_FLAGS])
    AC_SUBST([ONEMATH_LIBS])
    AC_SUBST([ONEMATH_LDFLAGS])
    AM_CONDITIONAL([HAVE_ONEMATH], [test x"$ONEMATH_AVAILABLE" = x"yes"])

    CXXFLAGS="$save_CXXFLAGS"
    LDFLAGS="$save_LDFLAGS"
    LIBS="$save_LIBS"
    CXXFLAGS="$save_CXXFLAGS"
    AC_LANG_POP([C++])
  fi
])
