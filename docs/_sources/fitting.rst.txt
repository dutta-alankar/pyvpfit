Fitting spectra
===============

The example files are in the ``examples`` directory of the repository.

Without prompts
---------------

::

   pyvpfit fit fort.13 --html report.html

The summary goes to ``fort.26`` (``-o`` to change), and the report is a single web page with the parameters and
zoomable plots. ``--add`` adds lines until the fit is acceptable, ``--evaluate`` gives errors and statistics without
fitting, ``--include old.26`` holds earlier lines fixed. ``pyvpfit fit -h`` lists the rest.

`Open the example report <example-report.html>`__ to try it.

.. image:: _static/report.png
   :class: only-light
   :alt: The interactive report for the example fit

.. image:: _static/report-dark.png
   :class: only-dark
   :alt: The interactive report for the example fit

In the browser
--------------

::

   pyvpfit gui spectrum.fits
   pyvpfit gui --start fort.13

Drag over the plot to add a region, switch to *Click to add a line* to place first guesses, edit either table, and press
*Fit*. The start file and results can be saved in VPFIT format. The page is served only to your own computer.
It has a light and a dark theme (:doc:`plotting`).

.. image:: _static/gui.png
   :class: only-light
   :alt: The browser interface with a spectrum, two regions and two lines

.. image:: _static/gui-dark.png
   :class: only-dark
   :alt: The browser interface with a spectrum, two regions and two lines

With VPFIT's prompts
--------------------

``pyvpfit`` alone asks what VPFIT asks, so existing scripts that feed it answers continue to work::

   printf 'f\n\nfort.13\nn\nn\n' | pyvpfit

The first answer chooses the mode, optionally followed by options:

=====  ==============================================
``i``  interactive setup of regions and first guesses
``f``  fit from a file
``d``  display a fit
``e``  errors and statistics only
``?``  help
=====  ==============================================

===============  ===================================================================
``ad p ks``      add lines until the χ² probability exceeds *p* and the K-S one *ks*
``lya``, ``??``  add only Ly-α, or unidentified lines
``zup z``        highest redshift of added lines
``ecol N f``     column limits for errors of saturated lines
``fixb b``       Doppler parameter given to added lines
``inc file``     hold the lines of an earlier ``fort.26`` fixed in the model
``cum file``     the same, and append each new result to it
===============  ===================================================================

Results
-------

For the example, ``fort.26`` contains:

.. literalinclude:: generated/fort.26
   :language: text

``! Stats:`` gives the number of iterations, reduced χ², pixels, degrees of freedom, probability, the number of lines
dropped and the corrected Akaike criterion. Each line has redshift, Doppler parameter (km/s) and log column density
(cm⁻²), each followed by its 1σ error. Errors come from the covariance matrix scaled by the reduced χ².
