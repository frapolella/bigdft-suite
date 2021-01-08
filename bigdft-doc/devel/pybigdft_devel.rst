PyBigDFT Development Guide
==========================

PyBigDFT is the high level python interface which you can use to drive BigDFT
calculations. PyBigDFT does not directly interface with any Fortran routines,
and instead only interfaces using the file system. When you wish to add new
high level features to the code, this can be the ideal entry point.

The shared language between the Fortran code of BigDFT and python is the
YAML markup language. Thanks to Futile, BigDFT's Fortran can still flexibily
handle complex input. Python dictionaries can be easily converted into
YAML. For this reason, many of the PyBigDFT classes inherit from dictionary
so that they can easily be serialized to a yaml format. 

API Documentation
-----------------

When adding new functionality to PyBigDFT, you should document each 
module according to the `Google Doc String<https://sphinxcontrib-napoleon.readthedocs.io/en/latest/example_google.html>`_
style. This will ensure that the API is automatically documented.


Make a notebook which demonstrates the functionality in PyBigDFT
----------------------------------------------------------------

For each new high level functionality, you should create a jupyter notebook which demonstrates the new capability.
The idea is to ensure continuity and to help acquainted users with the new feature.
Some examples of notebooks can be found on github_.

.. _github: https://github.com/luigigenovese/BigDFT-nb


Insert the notebook as a tutorial in the PyBigDFT documentation
---------------------------------------------------------------

Once an appropriate notebook has been written, this should be added to the tutorial directory (``BIGDFT_ROOT/PyBigDFT/source/tutorials``),
so that the documentation will be automatically generated and available as a tutorial at :ref:`pybigdft:pybigdft_tutorials`.
Check that this notebook is valid by making ``make check`` (and the package pytest_ with the plugin nbval_).

.. _pytest: https://docs.pytest.org/en/latest/
.. _nbval: https://nbval.readthedocs.io/en/latest/