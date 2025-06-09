REPORTS = $(REFERENCES:.ref.yaml=.report.yaml)

# exactfilter function
# Define exactfilter function for exact word matching
# Usage: $(call exactfilter,words,list)
exactfilter = $(foreach w,$(1),$(if $(filter $(w),$(2)),$(w)))

# sanitize CHECK_ONLY_RAW to space-separated CHECK_ONLY
sanitize_check_only = $(subst ,, ,$(patsubst [%,%],%,$(1)))

# Filter REPORTS basenames against sanitized CHECK_ONLY
filter_reports = \
  $(eval _CHECK_ONLY_OUT := $(call sanitize_check_only,$(1))) \
  $(eval _REPORT_BASENAMES := $(basename $(2))) \
  $(eval _FILTERED := $(call exactfilter,$(_CHECK_ONLY_OUT),$(_REPORT_BASENAMES))) \
  $(addsuffix .report.yaml,$(_FILTERED))

# If CHECK_ONLY_RAW is empty or undefined, build all reports
# Use all reports or filtered subset depending on CHECK_ONLY_RAW
REPORT_SUBSET = $(if $(strip $(CHECK_ONLY)), \
                   $(call filter_reports,$(CHECK_ONLY),$(REPORTS)), \
                   $(REPORTS))

%.report.yaml: %.ref.yaml %.out.yaml
	$(PYTHON) @FUTILE_PYTHONDIR@/fldiff_yaml.py -r $< -d $*.out.yaml -t $(srcdir)/tols.yaml --output $@
