import numpy as np
import pytest
from scipy.integrate import trapezoid

from pyvpfit import AtomTable, Component, Setup, Spectrum, load_spectrum, read_start
from pyvpfit.lsf import Resolution, convolve
from pyvpfit.params import ParameterMap
from pyvpfit.profiles import kh_ratio, line_tau
from pyvpfit.spectrum import air_to_vacuum, write_ascii, write_fits
from pyvpfit.startfile import read_components
from pyvpfit.stats import aicc, ks_normal, runs_prob

TABLE = AtomTable.load()


def test_atomic_data():
    line = TABLE.nearest("H", "I", 1216)
    assert line.wave == pytest.approx(1215.6701)
    assert TABLE.mass("C") == pytest.approx(12, abs=0.02)
    assert ("Fe", "II") in TABLE and ("Xx", "I") not in TABLE


def test_line_strength():
    """The integral of the optical depth over velocity is sqrt(pi) * TAU0 * f * lambda * N."""
    line = TABLE.nearest("C", "IV", 1548.2)
    velocity = np.linspace(-3000, 3000, 60001)
    tau = 1e13 * line_tau(line.wave * (1 + velocity / 299792.458), line, 0.0, 10.0)
    assert trapezoid(tau, velocity) == pytest.approx(1e13 * line.f * line.wave * 2.654e-15, rel=2e-3)


def test_damping_wing():
    line = TABLE.nearest("H", "I", 1215.67)
    wave = np.array([1225.0])
    u = 299792.458 * (line.wave / 1225.0 - 1) / 20
    core = line_tau(np.array([line.wave]), line, 0, 20.0)[0]
    a = line.gamma * line.wave * 1e-13 / (4 * np.pi * 20)
    assert line_tau(wave, line, 0, 20.0)[0] / core == pytest.approx(a / np.sqrt(np.pi) / u**2, rel=2e-3)


def test_kramers_heisenberg_asymmetry():
    """Near Ly-alpha the blue wing is weaker and the red wing stronger than Lorentzian."""
    lines = TABLE.ion("H", "I")
    blue, red = kh_ratio(np.array([1210.0, 1221.4]), lines)
    assert blue < 1 < red
    assert red - 1 == pytest.approx(1 - blue, rel=0.3)


@pytest.mark.parametrize("fwhm", [3.0, 6.6, 20.0])
def test_convolution_keeps_area(fwhm):
    wave = 5000 * np.exp(np.arange(4000) * 0.5 / 299792.458)
    flux = 1 - 0.8 * np.exp(-0.5 * ((np.arange(4000) - 2000) / 10) ** 2)
    out = convolve(wave, flux, Resolution(vfwhm=fwhm))
    assert (1 - out).sum() == pytest.approx((1 - flux).sum(), rel=1e-5)
    width = np.sqrt((10 * 0.5) ** 2 + (fwhm / 2.35482) ** 2)
    assert (1 - out).max() == pytest.approx(0.8 * 5 / width, rel=2e-3)


def test_start_file_formats(tmp_path):
    (tmp_path / "a.26").write_text(
        "%% q.fits 1 4000.0 4010.0 vfwhm=6.5\n! Stats: 1\n C IV 2.0000aa 0.00001 9.0bb 0.1 13.2 0.02 0 !\n"
    )
    (tmp_path / "a.13").write_text("   *\nq.fits 1 4000.0 4010.0 vfwhm=6.5\n   *\nC IV 13.2 2.0000aa 9.0bb\n")
    old, new = read_start(tmp_path / "a.26")[0], read_start(tmp_path / "a.13")[0]
    assert old.regions == new.regions
    a, b = old.components[0], new.components[0]
    assert (a.ion, a.N, a.z, a.b, a.tz, a.tb) == (b.ion, b.N, b.z, b.b, b.tz, b.tb) == (
        ("C", "IV"), 13.2, 2.0, 9.0, "aa", "bb",
    )  # fmt: skip
    assert read_components(tmp_path / "a.26")[0].ez == pytest.approx(1e-5)


def expand(comps, change=None, setup=None):
    pmap = ParameterMap(comps, TABLE, setup or Setup())
    x = pmap.start()
    for k, delta in (change or {}).items():
        x[k] += delta
    return pmap, pmap.expand(x)


def test_ties():
    comps = [
        Component("C", "IV", 13.0, 2.0, 10.0, tz="aa", tb="ba"),
        Component("Si", "IV", 12.5, 2.1, 5.0, tz="AA", tb="BA"),
        Component("H", "I", 14.0, 2.0, 20.0, tz="Q", tb="Q"),
    ]
    pmap, values = expand(comps)
    assert pmap.nfree == 5  # three columns, one redshift, one width
    assert values.z[1] == values.z[0] == 2.0
    assert values.b[1] == pytest.approx(10 * np.sqrt(TABLE.mass("C") / TABLE.mass("Si")))


def test_turbulent_tie():
    comps = [Component("C", "IV", 13, 2, 10, tb="ba", temp=1.0), Component("Si", "IV", 13, 2, 5, tb="BA", temp=1.0)]
    assert expand(comps)[1].b[1] == pytest.approx(10, rel=1e-3)


def test_summed_columns():
    comps = [Component("C", "IV", 13.5, 2.0, 8, tN="x"), Component("C", "IV", 13.0, 2.001, 8, tN="x")]
    setup = Setup(lastchtied="v")
    _, values = expand(comps, setup=setup)
    assert 10 ** values.N[0] + 10 ** values.N[1] == pytest.approx(10**13.5)


def test_statistics():
    rng = np.random.default_rng(1)
    residual = rng.normal(size=2000)
    assert ks_normal(residual)[1] > 0.01
    assert ks_normal(residual * 2)[1] < 1e-6
    assert runs_prob(np.sort(residual)) < 1e-10
    assert aicc(285.97, 6, 284) == pytest.approx(298.27, abs=0.01)


def test_air_wavelengths():
    assert air_to_vacuum(np.array([5000.0]))[0] == pytest.approx(5001.394, abs=0.003)


def test_spectrum_files(work):
    spec = load_spectrum("civ.txt")
    assert spec.resolution.vfwhm == 6.6
    write_fits(spec, "a.fits", "popler")
    again = load_spectrum("a")
    np.testing.assert_allclose(again.flux, spec.flux)
    np.testing.assert_allclose(again.err, spec.err)
    np.testing.assert_allclose(again.wave, spec.wave, atol=2e-5)
    write_ascii(spec, "b.txt", True)
    np.testing.assert_allclose(load_spectrum("b.txt").cont, spec.cont)
    with pytest.raises(FileExistsError):
        write_fits(spec, "a.fits")
    with pytest.raises(FileNotFoundError):
        load_spectrum("missing.fits")


def test_bad_pixels_are_ignored():
    spec = Spectrum(np.arange(5.0) + 1, np.ones(5), np.array([1, -1, 0, 1, 1.0]))
    assert spec.good.tolist() == [True, False, False, True, True]
