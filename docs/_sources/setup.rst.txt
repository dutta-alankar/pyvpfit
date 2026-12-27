Setup file
==========

One option per line; ``!`` starts a comment. Names are those of VPFIT. An option that has no effect in pyvpfit is
reported when the file is read.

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
============================================================  =========================================================================

Adding lines
------------

========================  =================================================================
``adsplit``               bias towards splitting a line rather than adding elsewhere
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
``khspec``                            Kramers–Heisenberg profile for the H I Lyman series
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
