SPHINX_SRCS = index.rst conf.py domain.rst harmonics.rst iobox.rst mp_quadrature.rst numerics.rst

doc: $(SPHINX_SRCS)
	sphinx-build $(srcdir) "sphinx"

EXTRA_DIST = $(SPHINX_SRCS)

CLEANFILES = sphinx

PHONY = doc
