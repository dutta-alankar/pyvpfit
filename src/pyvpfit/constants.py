"""Physical constants and unit conversions used throughout pyvpfit."""

C_KMS = 299792.458  #: speed of light, km/s
LYA = 1215.6701  #: reference wavelength (Angstrom) of the special ``<>``, ``__`` and ``>>`` entries
FWHM_SIGMA = 2.3548200450309493  #: FWHM / sigma for a Gaussian
#: Line-centre optical depth = TAU0 * N[cm^-2] * f * lambda[A] / b[km/s]
TAU0 = 1.4973612e-15
#: Damping parameter a = DAMP * Gamma[s^-1] * lambda[A] / b[km/s]
DAMP = 7.957747154594767e-15
#: Thermal broadening: b^2[km^2/s^2] = THERMAL * T[K] / m[amu]
THERMAL = 2 * 1.380649e-23 / 1.66053906660e-27 * 1e-6
#: Rest wavelength (Angstrom) of the hydrogen Lyman limit
LYMAN_LIMIT = 911.7536
