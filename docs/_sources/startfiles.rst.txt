Start files
===========

``fort.13`` style::

      *
   civ.txt  1  4642.0 4648.0  vfwhm=6.6
   civ.txt  1  4650.0 4655.0  vfwhm=6.6
      *
    C IV  13.2  2.00001aa  9.0
    C IV  12.8  2.00022    10.0F

Between the asterisks: file, order, and vacuum wavelength limits of each region, then an optional resolution. After the
second: ion, log column density, redshift, Doppler parameter, and optionally turbulence, temperature, region number.
``fort.26`` files, where regions start with ``%%`` and lines give *z*, *b*, *N*, are read as well, so a result can be
the next start file. If no lines are given with ``--add`` they are found automatically.

Resolution
----------

=====================  ==========================
``vfwhm=``, ``vsig=``  Gaussian FWHM or σ in km/s
``wfwhm=``, ``wsig=``  Gaussian FWHM or σ in Å
``pfinst=file``        a tabulated profile
=====================  ==========================

Without one of these the ``RESVEL`` entry of the spectrum's header is used.

Flags on parameters
-------------------

* An upper-case letter with no lower-case partner fixes the value: ``2.0F``.
* The same letters in lower and upper case tie parameters: the value marked ``aa`` is fitted and those marked ``AA``
  follow it. Tied Doppler parameters scale with atomic mass as for thermal broadening. With turbulence and temperature
  columns they are split into turbulent and thermal parts.
* On column densities, letters after ``lastchtied`` in the alphabet mark sums: the first value is the total.

Special entries
---------------

======  =========================================
``<>``  continuum: level and slope over a region
``__``  zero level
``>>``  velocity shift of a region
``~~``  velocity distortion, linear in wavelength
``??``  an unidentified line
======  =========================================

``~~`` is an addition of pyvpfit. Its first value is a slope in km/s per Å, and it applies to all regions unless a region
number is given::

    ~~  0.0  2.0SZ  0.0SB

It needs the setup option ``distortion step file1 [file2 ...]``: the derivative step of the slope, and one file per region
(the last is used for the remaining regions). Each row of a file is an exposure setting: lowest, central and highest
wavelength in Å, and exposure time. The shift at a wavelength is the slope times its distance from the central
wavelength, averaged over the settings that cover it, weighted by exposure time.

Variation of constants
----------------------

With ``novars 4`` in the setup file every line has a fourth parameter. Flagged with a letter other than ``m`` it is
Δα/α, using the *q* coefficients of the atomic data; with ``m`` it is Δμ/μ.

Spectra
-------

FITS images and old IRAF ``.imh`` images with linear, log-linear or polynomial (including echelle) wavelengths, UVES_popler output, FITS binary
tables, and ASCII tables of wavelength, flux, error and continuum are read. Separate error and continuum files are
found through the usual ``SIGFILE`` and ``CONTFILE`` keywords or by name.
