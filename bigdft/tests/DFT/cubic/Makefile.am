# Give here the list of existing tests
tests_cpu_only = kpts FeHyb
tests_cpu_only_long = H Mn2 SIC H-Rydberg H-HF
tests_ocl_only = OCL

#initialize
SHORT_TESTDIRS =
LONG_TESTDIRS =
EXTRA_TESTDIRS =

#This will run the automatic tests also for GPU
if USE_CUDA_GPU
  SHORT_TESTDIRS += GPU
else
  EXTRA_TESTDIRS += GPU
endif
if USE_OCL
  SHORT_TESTDIRS += $(tests_ocl_only)
  EXTRA_TESTDIRS += $(tests_cpu_only) $(tests_cpu_only_long)
else
#Add H (box too small) and kpts (different algorithm) only if we do not use OCL (see README)
#OCL not implemented with spin=4 (Fehyb and Mn2)
  SHORT_TESTDIRS += $(tests_cpu_only)
  LONG_TESTDIRS += $(tests_cpu_only_long)
  EXTRA_TESTDIRS += $(tests_ocl_only)
endif
if HAVE_PSPIO
  SHORT_TESTDIRS += PSPIO
endif

SHORT_TESTDIRS += C \
	taskgroups \
	O2-Spin \
	NLCC \
	PAW-GGA \
        Mg-cubic \
        Na8-multipole \
        C2-chain \
        SiH4-collocation \
        ElectField \
        Li+ \
	IO

LONG_TESTDIRS += $(SHORT_TESTDIRS) \
	  AgBulk \
	  H2-spin \
	  SiH4 \
	  NaCl \
	  Ca2 \
	  H2O-CP2K \
	  SiBulk \
	  TiMix \
	  TiSmear \
	  Cavity \
	  ElectronGas \
	  CH4-D3 \
	  PAW \
    occupancy \
	  counterions

EXTRA_DIST =

# Give here the pseudo-potentials used by each test.
H.psp: psppar.H
Li+.psp: psppar.Li
H2-spin.psp: HGH/psppar.H
SiH4.psp: HGH-K/psppar.H HGH-K/psppar.Si
TiMix.psp: HGH-K/psppar.Ti HGH/psppar.Na
TiSmear.psp: HGH-K/psppar.Ti HGH/psppar.Na
NaCl.psp: HGH/psppar.Na HGH/psppar.Cl
Ca2.psp: psppar.Ca
Mn2.psp: psppar.Mn
H2O-CP2K.psp: HGH/psppar.H HGH/psppar.O
SiBulk.psp: HGH-K/psppar.Si
AgBulk.psp: HGH/psppar.Ag
FeHyb.psp: HGH/psppar.Fe
GPU.psp: HGH/psppar.Si
OCL.psp: HGH/psppar.Si
O2-Spin.psp: HGH-K/psppar.O
ElectField.psp: HGH-K/psppar.H HGH-K/psppar.O
PAW-GGA.psp: C.GGA_PBE-JTH.xml
PSPIO.psp: Li.UPF Si.pbe-hgh.UPF
IO.psp: psppar.H psppar.C
kpts.psp: HGH-K/psppar.Si psppar.C

SIC-test.post-in:
	if [ ! -d data-PZ ] ; then mkdir data-PZ; fi
	mv wavefunctions.gau data-PZ/

IO-test.post-in:
	if [ ! -d data-old ] ; then cp -rp $(abs_srcdir)/IO/data-old .; fi
IO_read.out.out: IO_write.out.out
IO_write.out.post-out:
	rm -rf data-read
	mv -f data-write data-read
	@sed -i "s/function                            : wavefunction-k001-NR.b000001/keys                                : wavefunction-k001-NR.b000001/" data-read/wavefunction.yaml

kpts_GrapheneRestart.out.out: kpts_Graphene.out.out
kpts_Graphene.out.post-out:
	rm -rf data-GrapheneRestart
	mv -f data-Graphene data-GrapheneRestart
	cat data-GrapheneRestart/wavefunction.yaml >> log-Graphene.yaml

# Define the precision for specific directories.
%.report: %.ref
	@case $< in \
          *.memguess.ref | *.out.ref) mode="--mode=bigdft";; \
          *) mode="";; \
        esac ; \
        case $* in \
          *)                    prec="1.1e-10" ;; \
        esac ; \
    echo "$(PYTHON) @FUTILE_PYTHONDIR@/fldiff.py $$mode --discrepancy=$$prec $*.out $<" ; \
	$(PYTHON) @FUTILE_PYTHONDIR@/fldiff.py $$mode --discrepancy=$$prec $*".out" $< | tee $@

%.report.yaml: %.ref.yaml
	@name=`basename $< .out.ref.yaml | sed "s/[^_]*_\?\(.*\)$$/\1/"`; \
	tols=`basename $< .out.ref.yaml` ;\
	if test -n "$$name" ; then log=log-$$name.yaml ; else log=log.yaml ; fi ;\
	echo "$(PYTHON) @FUTILE_PYTHONDIR@/fldiff_yaml.py -r $< -d $$log -t $(abs_top_srcdir)/tests/tols-BigDFT.yaml --label=$$tols -o $@" ; \
	$(PYTHON) @FUTILE_PYTHONDIR@/fldiff_yaml.py \
		-r $< -d $$log -t $(abs_top_srcdir)/tests/tols-BigDFT.yaml --label=$$tols -o $@

H-Rydberg-test.post-in:
	@if test -f "H.perf" ; then \
		echo >> H.yaml ; \
		echo "perf:" >> H.yaml ; \
		awk '{ printf("  %s: %s\n",$$1,$$2); }' H.perf >> H.yaml ; \
		echo "  multipole_preserving: Yes" >> H.yaml ; \
		rm H.perf; \
	fi

include $(srcdir)/../../check.mk
