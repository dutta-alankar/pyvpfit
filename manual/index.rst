pyvpfit
=======

Voigt profile fitting of absorption lines in spectra, in Python. pyvpfit replaces VPFIT 12.4 and its companion RDGEN:
it reads the same start files, setup files, atomic data and spectra, asks the same questions, and writes the same
summary files. It adds a Python interface, a browser interface, interactive reports
and use in Jupyter notebooks. New users can begin with :doc:`getting_started`.

.. image:: _static/overlay.png
   :class: only-light
   :alt: One absorption line fitted by VPFIT and pyvpfit; the two curves coincide to one part in 100000

.. image:: _static/overlay-dark.png
   :class: only-dark
   :alt: One absorption line fitted by VPFIT and pyvpfit; the two curves coincide to one part in 100000

.. toctree::
   :maxdepth: 2

   install
   getting_started
   notebook
   fitting
   startfiles
   setup
   plotting
   rdgen
   helpers
   api
   verification
   differences
