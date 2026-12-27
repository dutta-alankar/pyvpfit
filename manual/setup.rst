Setup file
==========

One option per line; ``!`` starts a comment. Names are those of VPFIT. An unknown option is reported when the
file is read. ``khform``, ``exactdamping`` and ``vpfitderivs`` are additions of pyvpfit.

Parameter limits
----------------

==============================  =====================================================================
``bvalmin``, ``bvalmax``        Doppler parameter limits in km/s; a second number applies to H I
``cvalmin``, ``cvalmax``        column density limits
``bltdrop``, ``clogltdrop``     drop a line with *b* below the first **and** log *N* below the second
``bgtdrop``, ``cvaldrop``       drop a line with *b* above, or log *N* below, this
``zerolevels``, ``contlevels``  limits of zero level and continuum adjustments
``lastchtied``                  last letter that ties, rather than sums, columns
``novars``                      3, or 4 to include Δα/α or Δμ/μ
==============================  =====================================================================

Iteration
---------

============================================================  =========================================================================
``chisqthres a c b n``                                        stop when the relative change of χ² is below *a* (or *b* when the reduced
                                                              χ² exceeds *c*), after at least *n* iterations
``maxitn``                                                    most iterations
``fdbstep``, ``fdzstep``, ``fdclog``, ``fdclin``, ``fd4vst``  derivative step sizes
``dropmode``, ``nofix``                                       what happens to lines tied to a dropped line
``internal lognscale``                                        scale of log *N* inside the minimiser; divides its derivative step
``vpfitderivs``                                               VPFIT's derivatives for tied widths and fixed lines (:doc:`differences`)
============================================================  =========================================================================

Adding lines
------------

========================  =================================================================
``adsplit``               bias towards splitting a line rather than adding elsewhere
``absigp``                split a line only where the fit is too deep by this many σ
``maxadrem``              most cycles of adding and removing
``akaike``                choose the number of lines by the corrected Akaike criterion
``guessline``             transition assumed for first guesses (default Ly-α)
``adcontf``, ``adzerof``  when to add a continuum or zero level adjustment
``xlink``, ``turbulent``  add a second ion with each line, with thermal or turbulent widths
========================  =================================================================

Profiles
--------

====================================  ============================================================
``nsubmin``, ``nsubmax``, ``nfwhmp``  sub-pixels per pixel, and how many are wanted per line width
``nchext``                            channels added around each region for the convolution
``khspec``                            Kramers–Heisenberg profile for H I above this column
``khform``                            ``vpfit`` (default) or ``standard`` formula for ``khspec``
``exactdamping``                      exact speed of light in damping wings (:doc:`differences`)
``distortion step file ...``          exposure settings for ``~~`` entries (:doc:`startfiles`)
``fcollallzn``                        include strong lines centred outside the regions
``llscol``                            column above which the Lyman limit is included
``sigscale``, ``sigscalemult``        factors applied to errors
====================================  ============================================================

Output
------

=============================================  =============================================
``wr26s``, ``wr13s``                           roots of summary files named after the region
``wr26prob``, ``wr26fs``, ``date``, ``vform``  extra content and layout of ``fort.26``
``nopchan``, ``pcvals``                        amount of screen output
``at``                                         plot attributes
=============================================  =============================================
