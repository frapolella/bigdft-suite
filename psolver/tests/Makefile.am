## Process this file with automake to produce Makefile.in

OTHERS = bench.csh \
	acc_F.20-100.ref \
	acc_S-128.20-100.ref \
	acc_P.20-100.ref \
	README \
	INSTALL \
	$(REFERENCES) \
	$(EXERCISE)

REFERENCES= PS_Check.ref.yaml \
   GPS_PCG.ref.yaml \
   PS_Basics.ref.yaml \
   PS_StressCheck.ref.yaml \
   GPS_mPB.ref.yaml \
   GPS_PI.ref.yaml \
   PS_Basics_ortho.ref.yaml

REPORTS = $(REFERENCES:.ref.yaml=.report.yaml)

EXERCISE = Exercise/plot.gnuplot \
	Exercise/PS_Exercise.tex \
	Exercise/accF.pdf \
	Exercise/accS.pdf \
	Exercise/fandg.pdf \
	Exercise/PvsF.pdf \
	Exercise/rhoSpotS.pdf \
	Exercise/accP.pdf \
	Exercise/emepot.pdf \
	Exercise/rhoFpotF.pdf

UNUSED = PS_StressCheck_angchange.f90

EXTRA_DIST =  tols.yaml psaccel.yaml $(OTHERS) $(UNUSED)

if USE_MPI
mpi_programs = PS_Check PS_Program PS_Exercise Generalized_PSolver Fock PS_StressCheck PSolver_examples
mpi_regtest = regtest report
endif

check_PROGRAMS = $(mpi_programs)

AM_FCFLAGS = -I./ -I$(top_srcdir)/src -I$(top_builddir)/src @LIB_ATLAB_CFLAGS@ @LIB_FUTILE_CFLAGS@ @MPI_INCLUDE@
AM_LDFLAGS = -L$(top_builddir)/src
if BUILD_DYNAMIC_LIBS
AM_LDFLAGS += -Wl,-rpath=$(abs_top_builddir)/src -Wl,-rpath=$(DESTDIR)$(libdir)
psolver_library = $(top_builddir)/src/libPSolver-1.so.@PSOLVER_MINOR_VERSION@
else
psolver_library = $(top_builddir)/src/libPSolver-1.a @LIB_PSOLVER_DEPS@
endif

PS_Check_SOURCES = PS_Check.f90 functions.f90
PS_Check_LDADD = $(psolver_library) @LIB_FUTILE_LIBS@ @LIB_ATLAB_LIBS@ @LINALG_LIBS@

PS_Program_SOURCES = PS_Program.f90 functions.f90
PS_Program_LDADD = $(psolver_library) @LIB_FUTILE_LIBS@ @LIB_ATLAB_LIBS@ @LINALG_LIBS@

PS_StressCheck_SOURCES = PS_StressCheck.f90
PS_StressCheck_LDADD = $(psolver_library) @LIB_FUTILE_LIBS@ @LIB_ATLAB_LIBS@ @LINALG_LIBS@

PS_Exercise_SOURCES = PS_Exercise.f90
PS_Exercise_LDADD = $(psolver_library) @LIB_FUTILE_LIBS@ @LIB_ATLAB_LIBS@ @LINALG_LIBS@

Generalized_PSolver_SOURCES = Generalized_PSolver.f90
Generalized_PSolver_LDADD = $(psolver_library) @LIB_FUTILE_LIBS@ @LIB_ATLAB_LIBS@ @LINALG_LIBS@

PSolver_examples_SOURCES = PSolver_examples.f90 functions.f90
PSolver_examples_LDADD = $(psolver_library) @LIB_FUTILE_LIBS@ @LIB_ATLAB_LIBS@ @LINALG_LIBS@

Fock_SOURCES = Fock.f90 functions.f90
Fock_LDADD = $(psolver_library) @LIB_FUTILE_LIBS@ @LIB_ATLAB_LIBS@ @LINALG_LIBS@ $(FCLIBS)

if BUILD_DYNAMIC_LIBS
PS_Check_LDADD += @LIB_FUTILE_LIBS@
PS_Program_LDADD += @LIB_FUTILE_LIBS@
PS_StressCheck_LDADD += @LIB_FUTILE_LIBS@
PS_Exercise_LDADD += @LIB_FUTILE_LIBS@
Generalized_PSolver_LDADD += @LIB_FUTILE_LIBS@
PSolver_examples_LDADD += @LIB_FUTILE_LIBS@
Fock_LDADD += @LIB_FUTILE_LIBS@
endif

CLEANFILES = malloc.prc time.prc *.out.yaml *.report.yaml report report_remarks *dat fort* log.yaml time.yaml *.CUBE

#PS_Check.out.yaml: PS_Check Generalized_PSolver
#	-$(run_parallel) ./PS_Check -n [57,48,63] -g F > PS_Check.out.yaml
#	-$(run_parallel) ./PS_Check -n [64,64,64] -g P >> PS_Check.out.yaml
#	-$(run_parallel) ./PS_Check -n [32,64,48] -g S >> PS_Check.out.yaml
#	-$(run_parallel) ./Generalized_PSolver -n [57,49,63] -m PI -i '{environment: {input_guess: No}}'
#	cat log.yaml >> PS_Check.out.yaml
#	-$(run_parallel) ./Generalized_PSolver -n [57,49,63] -m PCG -i '{environment: {input_guess: No}}'
#	cat log.yaml >> PS_Check.out.yaml
#	cp PS_Check.out.yaml tmp
#	cat tmp | grep -v 'Unable to read mpd.hosts' > PS_Check.out.yaml
#	rm tmp

check: $(mpi_regtest) #PS_Basics.out.yaml PS_Check.out.yaml PS_Check.ref.yaml tols.yaml report

# PS_Basics.report.yaml: PS_Basics.ref.yaml PS_Basics.out.yaml
# 	$(PYTHON) @FUTILE_PYTHONDIR@/fldiff_yaml.py \
# 		-r $< -d PS_Basics.out.yaml -t $(srcdir)/tols.yaml \
# 	        --output $@

# PS_Check.report.yaml: PS_Check.ref.yaml PS_Check.out.yaml
# 	$(PYTHON) @FUTILE_PYTHONDIR@/fldiff_yaml.py \
# 		-r $< -d PS_Check.out.yaml -t $(srcdir)/tols.yaml \
# 	        --output $@

report: $(REPORTS)
	@if test $(MAKELEVEL) = 0 ; then $(PYTHON) @FUTILE_PYTHONDIR@/report.py ; fi

%.report.yaml: %.ref.yaml %.out.yaml
	$(PYTHON) @FUTILE_PYTHONDIR@/fldiff_yaml.py -r $< -d $*.out.yaml -t $(srcdir)/tols.yaml --output $@

regtest: PS_Program PS_Exercise PS_Check Generalized_PSolver PS_StressCheck Fock
	$(PYTHON) @FUTILE_PYTHONDIR@/f_regtest.py --fldiff=@FUTILE_PYTHONDIR@/fldiff_yaml.py \
	       --tols=$(srcdir)/tols.yaml --srcdir=$(srcdir) \
	       --exclusive=${CHECK_ONLY}

define F_REGTEST_INSTRUCTIONS
- PS_Basics_ortho:
   binary: PS_Program
   runs:
    - $(run_parallel) ./PS_Program -n [57,48,63] -g F $(or $(PSOLVER_ACCEL),)
    - $(run_parallel) ./PS_Program -n [64,64,64] -g P $(or $(PSOLVER_ACCEL),)
    - $(run_parallel) ./PS_Program -n [32,64,48] -g S $(or $(PSOLVER_ACCEL),)
    - $(run_parallel) ./PS_Program -n [32,64,48] -g W $(or $(PSOLVER_ACCEL),)
- PS_Basics:
   binary: PS_Program
   runs:
    # broken - $(run_parallel) ./PS_Program -n [57,48,63] -g F $(or $(PSOLVER_ACCEL),) > PS_Basics.out.yaml
    - $(run_parallel) ./PS_Program -n [64,64,64] -g P $(or $(PSOLVER_ACCEL),)
    - $(run_parallel) ./PS_Program -n [32,64,48] -g S $(or $(PSOLVER_ACCEL),)
    - $(run_parallel) ./PS_Program -n [32,64,48] -g S -d [90,89,90] $(or $(PSOLVER_ACCEL),)
    - $(run_parallel) ./PS_Program -n [32,64,48] -g S -d [90,60,90] $(or $(PSOLVER_ACCEL),)
    # broken - $(run_parallel) ./PS_Program -n [32,64,48] -g W $(or $(PSOLVER_ACCEL),) >> PS_Basics.out.yaml
- PS_Check:
   runs:
    - $(run_parallel) ./PS_Check -n [57,48,63] -g F -a $(or $(run_cuda),"no")
    - $(run_parallel) ./PS_Check -n [64,64,64] -g P -a $(or $(run_cuda),"no")
    - $(run_parallel) ./PS_Check -n [32,64,48] -g S -a $(or $(run_cuda),"no")
    - $(run_parallel) ./PS_Check -n [51,55,64] -g W -a $(or $(run_cuda),"no")
- GPS_PCG:
   binary: Generalized_PSolver
   runs:
    # PCG from psolver, ortho and check also some dsurfdrho subroutines with -c option.
    - $(run_parallel) ./Generalized_PSolver -n [57,49,63] -m PCG -c yes -l no -a $(or $(run_cuda),"no")
    # PCG from psolver, ortho with internal cavity vector built from eps in pkernel_set_epsilon.
    - $(run_parallel) ./Generalized_PSolver -n [57,49,63] -m PCG -b yes -l no -a $(or $(run_cuda),"no")
    # PCG from psolver, non-ortho
    - "$(run_parallel) ./Generalized_PSolver -n [60,78,70] -m PCG -f [90,41,90] -g S -i '{environment: {itermax: 16}}' -l no -a $(or $(run_cuda),'no')"
    # PCG from Generalized_PSolver, wire bc
    - $(run_parallel) ./Generalized_PSolver -n [60,78,70] -m PCG -g W -l no -a $(or $(run_cuda),"no")
    # PCG from Generalized_PSolver, non-ortho
    - $(run_parallel) ./Generalized_PSolver -n [60,78,70] -m VAC -e 5 -g S -f [90,41,90] -l no -a $(or $(run_cuda),"no")
- GPS_PI:
   binary: Generalized_PSolver
   runs:
    # PI from psolver, ortho
    - $(run_parallel) ./Generalized_PSolver -n [57,49,63] -m SC -l no -a $(or $(run_cuda),"no")
    # PI from psolver, ortho with internal cavity vector built from eps in pkernel_set_epsilon.
    - $(run_parallel) ./Generalized_PSolver -n [57,49,63] -m SC -b yes -l no -a $(or $(run_cuda),"no")
    # PI from Generalized_PSolver, non-ortho
    - $(run_parallel) ./Generalized_PSolver -n [60,78,70] -m VAC -e 6 -g S -f [90,41,90] -l no -a $(or $(run_cuda),"no")
- GPS_mPB:
   binary: Generalized_PSolver
   runs:
    # mPB from psolver, ortho
    - "$(run_parallel) ./Generalized_PSolver -n [60,78,70] -m PCG -g S -p yes -i '{environment: {minres: 1.e-6, pb_minres: 1.e-6}}' -l no -a $(or $(run_cuda),'no')"
    # mPB from Generalized_PSolver, non-ortho
    - $(run_parallel) ./Generalized_PSolver -n [60,78,70] -m VAC -e 8 -g S -f [90,41,90] -p yes -l no -a $(or $(run_cuda),"no")
- PS_StressCheck:
   runs:
    # Check stress on x,y,z direction individually
    - $(run_parallel) ./PS_StressCheck -n 50 -g P -s 50
    # Check stress on x,y,z direction concurrently
    - $(run_parallel) ./PS_StressCheck -n 50 -g P -s 50 -v yes
    # Check stress on x,y,z direction individually for a non-orthorhombic cell
    - $(run_parallel) ./PS_StressCheck -n 50 -g P -s 50 -d [47,60,80]
- Fock:
   runs:
    - $(run_parallel) ./Fock -g F -n [100,70,90] -o [7,5] -a $(or $(run_cuda),"no")
    - $(run_parallel) ./Fock -g W -n [100,70,90] -o [7,5] -a $(or $(run_cuda),"no")
    - $(run_parallel) ./Fock -g S -n [100,70,90] -o [7,5] -a $(or $(run_cuda),"no")
    - $(run_parallel) ./Fock -g P -n [100,70,90] -o [7,5] -a $(or $(run_cuda),"no")
endef
export F_REGTEST_INSTRUCTIONS
