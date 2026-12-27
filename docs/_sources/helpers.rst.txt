Helper programs
===============

The VPFIT distribution contains several small programs that its manual does not describe. This page documents what they
do, as found from their prompts and introductory comments and by running them, and the pyvpfit command that replaces each.
Every command accepts ``--help``. Without arguments, all but ``pyvpfit-flgen`` ask for them.

pyvpfit-rhedit
--------------

Lists or edits a FITS header. The request is one line, *filename keyword value action*::

   pyvpfit-rhedit spectrum.fits                    # list the header
   pyvpfit-rhedit spectrum.fits RESVEL 6.6         # set a keyword
   pyvpfit-rhedit spectrum.fits RESVEL 6.6 d       # delete it

pyvpfit-chisum26
----------------

Adds up χ² and degrees of freedom over a file of many fits (concatenated ``fort.26`` files), to judge a whole sample::

   cat f26.* > all.26
   pyvpfit-chisum26 all.26

It prints total χ², total degrees of freedom, the number of fits, and the values of the last fit. The original reads
the normalized χ² and degrees of freedom from the 10th and 12th items of a fit's first line, an old layout that
VPFIT 12.4 no longer writes, so it gives zero for present files. The replacement also reads the ``! Stats:`` lines.

pyvpfit-ginsert
---------------

Copies a file and adds the same lines after every line of it, for example to turn a list of files into a command file::

   pyvpfit-ginsert files.txt commands.txt -a "dc" -a "wr out.fits"

pyvpfit-gen-vpin
----------------

Turns the printed line table of RDGEN's ``ab`` (``fort.9``) into fitting regions for VPFIT::

   pyvpfit-gen-vpin spectrum.fits fort.9 vpin.dat --order i --limits 4.5 0 20 5

The limits are a significance and a probability threshold, and the largest and smallest number of channels added beyond
a line. Regions are in decreasing wavelength unless ``--order i`` is given. In tests the original wrote a wrong first or
last region; the replacement does not, and it merges regions that overlap. ``pyvpfit-autovpin`` is a fuller version,
with Lyman series regions.

pyvpfit-tabsort
---------------

Merges one or more ``fort.26`` files into a single table of ions sorted by redshift, without the region lines::

   pyvpfit-tabsort f26.a f26.b -o sorted.26 --logn 13 0 --drop "??" HI

Limits on log *N*, *z* and *b* are given as low and high values, with zero for no limit. ``--lya-only`` keeps H I.
The original wrote unreadable values when compiled with a present-day compiler, so the output could not be compared.

pyvpfit-atomtab
---------------

Updates wavelengths and oscillator strengths in an ``atom.dat`` file from another table, for which the original
expected J. X. Prochaska's line list. Rows hold a wavelength, an ion, a number and an oscillator strength, such as
``1550.7700  CIV  1550  0.09522``::

   pyvpfit-atomtab atom.dat newlines.dat atom.new

A line is replaced if the other table has the same ion within ``--tolerance`` (0.1 Å); damping constants, masses and
comments stay. Changed lines end in ``updated`` (``Prochaska`` in the original) and are printed for checking. Lines only
in the other table are not added. The original's exact matching rule could not be established.

pyvpfit-flgen
-------------

Makes start files with Lyman series regions from a file of Ly-α fits. Each fit with an H I line above the threshold
gives one file, ``fl001.13``, ``fl002.13`` and so on::

   pyvpfit-flgen fort.26 --threshold 14.5

The source of the original in VPFIT 12.4 has an incomplete statement and does not compile. The replacement follows its
introductory comment and was not compared.
