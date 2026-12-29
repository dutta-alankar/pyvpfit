Installation
============

Python 3.10 or later is needed; 3.10 to 3.14 are tested, on Linux and macOS. Windows is not tested. ::

   pip install git+https://github.com/dutta-alankar/pyvpfit

To use it in a Jupyter notebook as well (:doc:`notebook`)::

   pip install "pyvpfit[notebook] @ git+https://github.com/dutta-alankar/pyvpfit"

No compiler, PGPLOT or CFITSIO is required. The commands installed are:

=====================  ========================================================
``pyvpfit``            the fitting program
``pyrdgen``            reading, editing, measuring and plotting spectra (RDGEN)
``pyvpfit-hedit``      show or change FITS header keywords
``pyvpfit-autovpin``   make fitting regions from a list of detected lines
``pyvpfit-lyregset``   add higher Lyman series regions to a Ly-α fit
``pyvpfit-bintofits``  ASCII or binary-table spectrum to separate FITS files
=====================  ========================================================

Seven smaller programs are described in :doc:`helpers`.

Environment variables have the same meaning as for VPFIT:

``VPFSETUP``
   the setup file (:doc:`setup`). Defaults apply if it is not set.
``ATOMDIR``
   an atomic data file. The packaged table holds the values of the VPFIT 12.4 ``atom.dat``.
``VPFPLOTS``
   plot commands applied at the start.

``PYVPFIT_THEME`` is new: ``light`` or ``dark`` plots (:doc:`plotting`).
