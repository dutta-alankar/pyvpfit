Differences from VPFIT
======================

pyvpfit was written from the published manuals and the physics of line absorption, and checked by running VPFIT, not by
translating it.

Choices that follow VPFIT
-------------------------

Running the original showed a few conventions that its manual does not mention. pyvpfit follows them by default where
they affect the answer only slightly, so that results agree.

* **Speed of light in the damping constant.** VPFIT uses 3×10⁵ km/s when it works out the damping parameter, which makes
  the damping wings 0.07% weaker than the exact Voigt function. RDGEN uses the exact value. ``pyvpfit`` and
  ``pyrdgen`` each do the same. The setup option ``exactdamping`` uses the exact value in fits as well; for a damped
  Ly-α line it lowers log *N* by about 0.0003.
* **Kramers–Heisenberg profile.** With ``khspec``, H I columns above the given value use equations 4 and 6 of Lee, Webb
  & Carswell (2020, MNRAS 491, 5555) for the whole Lyman series, between 915 and 1400 Å at rest. Optical depths agree
  with VPFIT within 0.2% over the ranges in :doc:`verification`. Close to 980 Å the difference reaches about 2%. The
  published formula weights each term by the product of the photon and transition frequencies, where the usual
  dispersion formula has the photon frequency squared. Far from the lines the two differ by 10 to 50%.
  ``khform standard`` selects the usual formula.

Numerical differences
---------------------

* **Tied widths.** For *b* values tied through an assumed turbulence or temperature, VPFIT takes derivatives as if both
  widths changed by the same amount. Its error on *b* is then too small (by 20% in the test case, compared with a direct
  χ² scan), and with a thermal tie its iterations circle near a point that is not the minimum and never stop. pyvpfit
  uses the correct derivatives. ``vpfitderivs`` reproduces VPFIT's.
* **Earlier lines held fixed** (``inc``). VPFIT leaves the fixed lines out of its derivatives, so errors come out up to
  4% smaller. ``vpfitderivs`` reproduces this too.
* **Linear column densities.** VPFIT needs a stricter ``chisqthres`` than usual to reach the minimum, and prints the
  error of log *N* multiplied by 10¹⁴ in place of the error of *N*. pyvpfit prints the error of *N*.
* Iteration counts differ, as the minimiser is a different implementation.

Setup options without a visible effect in VPFIT 12.4
----------------------------------------------------

* ``distortion`` reads its files, but changed nothing in any fit tried. pyvpfit's model (:doc:`startfiles`) is therefore
  an interpretation: a velocity shift proportional to the distance from the centre of each exposure setting. It has been
  tested on synthetic data only, not against VPFIT.
* ``absigp`` ("line search lower level for splitting") made no difference in tests of automatic line addition. pyvpfit
  takes it literally: a line is split only where the fit is too deep by that many σ.
* ``lognscale`` acts in VPFIT only when written ``internal lognscale``. VPFIT then prints errors of log *N* that are wrong
  by the same factor; those of pyvpfit are right.

RDGEN
-----

The commands compared with the original are listed in :doc:`verification`. For the others:

* ``ad`` and ``sz``: the compiled original crashes, so there is nothing to compare with.
* ``hd``: the original gave an infinite continuum for every reply tried. pyrdgen corrects the data with the extinction
  curve of Cardelli, Clayton & Mathis (1989).
* ``ab`` finds the same lines, but its limits differ by up to 0.12 Å and equivalent widths by about half their error
  in the test spectrum.
* ``no`` draws different random numbers. ``mf`` differs in the first p1 pixels.
* ``st``, ``rc`` and ``sw`` keep the fluctuation array too; RDGEN leaves the current one in place.
* ``gm`` writes ``tempmet.junk`` as RDGEN does, but does not run it. ``mu`` replaces ``*`` in the template by each file
  name, which the compiled original did not.
* ``tf``, ``wr``, ``ul`` and the plotting and cursor commands have only their own tests, or none.

Automatic line addition follows the documented strategy, but in crowded spectra it may add lines in a different order
from VPFIT and so reach a different, equally acceptable, set.

Licence
-------

pyvpfit is distributed under the MIT licence. VPFIT and RDGEN are by R. F. Carswell and J. K. Webb, under the GNU General
Public License. The unmodified copy in ``reference/`` keeps that licence and is not part of the installed package. Please
cite VPFIT (Carswell & Webb 2014, Astrophysics Source Code Library, ascl:1408.015) for the method.
