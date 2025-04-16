# To be installed:
dynlibdir        = $(libdir)
lib_LIBRARIES    = libPSolver-1.a
module_DATA      = $(modules)
dynlib_DATA      = $(psolver_dynlib)
noinst_DATA      = $(psolver_linklib)

# Static or dynamic library
psolver_dynamic_library = libPSolver-1.so.@PSOLVER_MINOR_VERSION@.0.@PSOLVER_MICRO_VERSION@
psolver_library_soname  = libPSolver-1.so.@PSOLVER_MINOR_VERSION@

if BUILD_DYNAMIC_LIBS
psolver_dynlib = $(psolver_dynamic_library)
psolver_linklib = $(psolver_library_soname)
psolver_library = $(psolver_library_soname)
else
psolver_dynlib =
psolver_linklib =
psolver_library = libPSolver-1.a @LIB_PSOLVER_DEPS@
endif

# C objects
c_level = PS_input_variables_fetch.c

PS_input_variables_fetch.o: PS_input_variables_definition-inc.h
#build the fortran include file with the stream of input variables into a local string
#the sed command below will transform the entire yaml document into a c string, to be passed to fortran
PS_input_variables_definition-inc.h: PS_input_variables_definition.yaml
	$(SED) -e "s/^/\"/;s/$$/\\\n\"/" $< > $@

DISTCLEANFILES = PS_input_variables_definition-inc.h

fdder_file=FDder.f90

#add a switch in the future to account for non ifx compiler
# the onemath file is only temporarily here but the estimate memory needs interface should be cleaned
DPCPP_SOURCES = dpcppfft.cpp gpu_psolver.cpp dpcppfft_onemath.cpp


if HAVE_DBFFT
DPCPP_SOURCES += gpu_psolver_bbfft.cpp
endif

if HAVE_ONEMATH
DPCPP_SOURCES += gpu_psolver_onemath.cpp
endif

# Code source.
if USE_CUDA_GPU
CUDA_SOURCES = cufft.cu cuda_util.cu gpu_psolver_cufft.cu
CUDA_OBJS = cufft.o
else
CUDA_SOURCES = cufft_fake.f90
CUDA_OBJS = cufft_fake.o
endif
libPSolver_1_a_SOURCES = Build_Kernel.f90 \
	scaling_function.f90 \
	PSolver_Base_new.f90 \
	PSolver_Core.f90 \
	workarrays.f90 \
	wofz.f90 \
	$(CUDA_SOURCES) \
	Poisson_Solver.f90 \
	environment.f90 \
	PStypes.f90 \
	PSbox.f90 \
	PSbase.f90 \
	exctx_calculation.f90 \
	gpu_fft_interfaces.f90 \
	$(fdder_file) \
	$(c_level) \
    $(DPCPP_SOURCES)

# Modules.
if CAPITALIZE
modules = POISSON_SOLVER.@MODULE_EXT@ \
	PSOLVER_ENVIRONMENT.@MODULE_EXT@ \
	PSCORE.@MODULE_EXT@ \
	PSTYPES.@MODULE_EXT@ \
	PSBASE.@MODULE_EXT@ \
	PSBOX.@MODULE_EXT@ \
	PSOLVER_WORKARRAYS.@MODULE_EXT@ \
	GPU_FFT_INTERFACES.@MODULE_EXT@ \
	FDDER.@MODULE_EXT@
else
modules = poisson_solver.@MODULE_EXT@ \
	psolver_environment.@MODULE_EXT@ \
	pscore.@MODULE_EXT@ \
	pstypes.@MODULE_EXT@ \
	psbase.@MODULE_EXT@ \
	psbox.@MODULE_EXT@ \
	psolver_workarrays.@MODULE_EXT@ \
	gpu_fft_interfaces.@MODULE_EXT@\
	fdder.@MODULE_EXT@
endif

CLEANFILES = *.@MODULE_EXT@ $(psolver_dynamic_library) $(psolver_library_soname) libPSolver-1.so
SOURCES_MOD = PSolver_Main.f90 createKernel.f90
EXTRA_DIST = \
	gaussfit_wires.inc\
	gaussfit_Yukawa.inc\
	lazy_100.inc\
	lazy_14.inc\
	lazy_16.inc\
	lazy_20.inc\
	lazy_24.inc\
	lazy_2.inc\
	lazy_30.inc\
	lazy_40.inc\
	lazy_4.inc\
	lazy_50.inc\
	lazy_60.inc\
	lazy_6.inc\
	lazy_8.inc\
	lazy_ISF_100_2048.inc\
	lazy_ISF_14_2048.inc\
	lazy_ISF_16_2048.inc\
	lazy_ISF_16_2048.preinc\
	lazy_ISF_20_2048.inc\
	lazy_ISF_24_2048.inc\
	lazy_ISF_30_2048.inc\
	lazy_ISF_40_2048.inc\
	lazy_ISF_50_2048.inc\
	lazy_ISF_60_2048.inc\
	lazy_ISF_8_2048.inc\
	perfdata.inc\
	configure.inc.in\
	FiniteDiffCorff.inc\
	FiniteDiffCorff_2der.inc\
	PS_input_variables_definition.yaml \
	gpu_psolver_api.h \
	gpu_psolver.hpp \
	gpu_psolver_bbfft.hpp \
	gpu_psolver_onemath.hpp \
	$(SOURCES_MOD)

# Build targets.
if USE_CUDA_GPU
CONV_CHECK = conv_check_fft
else
CONV_CHECK = conv_check_fftw
endif
EXTRA_PROGRAMS = $(CONV_CHECK)
conv_check_fft_SOURCES = conv_check_fft.f90
conv_check_fft_LDADD = $(psolver_library) @LIB_ATLAB_LIBS@
conv_check_fftw_SOURCES = conv_check_fftw.f90 fftw.cpp
conv_check_fftw_LDADD = $(psolver_library) -lfftw3 -lfftw3_threads

if USE_CUDA_GPU
  HAVE_CUDA_FLAG = -DHAVE_CUDA
endif

AM_FCFLAGS = -I. -I$(srcdir) @LIB_ATLAB_CFLAGS@ @LIB_FUTILE_CFLAGS@ @MPI_INCLUDE@
AM_CPPFLAGS = -I. -I$(top_builddir) -I@CUDA_PATH@/include/ $(HAVE_CUDA_FLAG)
AM_LDFLAGS = -L$(top_builddir)/src

if BUILD_DYNAMIC_LIBS
LD_RPATH=-Wl,-rpath=$(DESTDIR)$(dynlibdir)
AM_LDFLAGS += $(LD_RPATH)
endif


SUFFIXES = .cu

NVCC = @NVCC@
NVCC_FLAGS = @NVCC_FLAGS@


#If SYCL is used, specific flags should be taken into account 
if HAVE_SYCL

AM_CXXFLAGS =@SYCL_FLAGS@ @SYCL_TARGETS@
AM_LDFLAGS +=@SYCL_FLAGS@  

#if oneMath is used
if HAVE_ONEMATH
AM_CXXFLAGS += @ONEMATH_FLAGS@
AM_LDFLAGS += @ONEMATH_LDFLAGS@
LDADD = @ONEMATH_LIBS@
endif

endif


# Dynamic library building
if HAVE_SYCL
#Currently (04/2025), problems if the link is done with ifx on AMD platforms, but it is ok with icpx.
$(psolver_dynamic_library): $(libPSolver_1_a_OBJECTS)
	$(CXX) $(AM_CXXFLAGS) $(CXXFLAGS) -shared $(LDFLAGS) $(AM_LDFLAGS) -Wl,-soname=$(psolver_library_soname) $(LD_RPATH) -o $@ $^ @LIB_PSOLVER_DEPS@ $(LIBS) $(CXXLIBS) $(LDADD)
	@chmod a+x $@
else
$(psolver_dynamic_library): $(libPSolver_1_a_OBJECTS)
	$(FC) $(FCFLAGS) -shared $(LDFLAGS) $(AM_LDFLAGS) -Wl,-soname=$(psolver_library_soname) $(LD_RPATH) -o $@ $^ @LIB_PSOLVER_DEPS@ $(LIBS) $(FCLIBS) $(LDADD)
	@chmod a+x $@
endif


$(psolver_library_soname): $(psolver_dynamic_library)
	ln -fs $^ $@
	ln -fs $@ libPSolver-1.so

install-data-hook:
	if test -n "$(psolver_dynlib)" ; then \
	  cd $(DESTDIR)$(dynlibdir) ; \
	  chmod a+x $(psolver_dynamic_library) ; \
	  ln -fs $(psolver_dynamic_library) $(psolver_library_soname) ; \
	  ln -fs $(psolver_library_soname) libPSolver-1.so ; \
	fi

#dependencies
$(modules): $(libPSolver_1_a_OBJECTS)
Poisson_Solver.o: $(SOURCES_MOD) configure.inc environment.o PStypes.o PSbox.o PSbase.o FDder.o workarrays.o PSolver_Base_new.o
PStypes.o: environment.o FDder.o workarrays.o
workarrays.o: environment.o FDder.o gpu_fft_interfaces.o
PSbox.o: PStypes.o PSbase.o
PSolver_Core.o: PSbase.o
PSolver_Base_new.o: PSbase.o workarrays.o PStypes.o PSolver_Core.o gpu_fft_interfaces.o
FDder.o scaling_function.o Build_Kernel.o wofz.o environment.o: PSbase.o
conv_check_fft.o: $(CUDA_OBJS) Poisson_Solver.o
conv_check_fftw.o: fftw.o Poisson_Solver.o
exctx_calculation.o: Poisson_Solver.o
gpu_fft_interfaces.o: $(CUDA_OBJS) PSbase.o

.cu.o:
	$(NVCC) $(NVCC_FLAGS) $(AM_CPPFLAGS) -c $< -o $@

#dpcppfft.o: dpcppfft.cpp
#	icpx -fsycl -O3 -c $< -o $@
