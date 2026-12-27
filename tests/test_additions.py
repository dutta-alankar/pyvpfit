"""Setup options, IRAF images, RDGEN rules and helper programs, checked against values from VPFIT 12.4."""

import numpy as np
import pytest
from astropy.io import fits

from pyvpfit import AtomTable, Setup, fit, load_spectrum, read_start
from pyvpfit.helpers import atomtab, chisum26, flgen, gen_vpin, ginsert, rhedit, tabsort
from pyvpfit.iraf import read_imh, write_imh
from pyvpfit.model import distortion_offset, read_distortion
from pyvpfit.profiles import VPFIT_DAMPING, kh_ratio, line_tau
from pyvpfit.rdgen import Rdgen, running_quantile
from pyvpfit.setupfile import Setup as SetupFile


def hydrogen():
    return [x for x in AtomTable.load().ion("H", "I") if x.f > 1e-10]


@pytest.mark.parametrize(
    ("rest", "expected"),
    [(1042.055138, 0.122083), (1075.458647, 0.006328), (1245.288221, 1.816403), (1326.491228, 0.178587)],
)
def test_kramers_heisenberg_matches_vpfit(rest, expected):
    """Optical depths printed by VPFIT with khspec on, for log N = 22.5 and b = 20."""
    wave = np.array([rest])
    lines = hydrogen()
    tau = 10**22.5 * sum(line_tau(wave, x, 0.0, 20.0) for x in lines) * kh_ratio(wave, lines)
    assert tau[0] == pytest.approx(expected, rel=2e-3)


def test_khspec_forms():
    setup = SetupFile()
    assert setup.khspec is None
    setup.apply("khspec")
    assert setup.khspec == 1e19
    setup.apply("khspec 1.0d20")
    setup.apply("khform standard")
    assert setup.khspec == 1e20 and setup.khform == "standard"


def test_damping_constant_option():
    line = hydrogen()[0]
    wing = np.array([line.wave + 20])
    exact = line_tau(wing, line, 0.0, 20.0)[0]
    assert line_tau(wing, line, 0.0, 20.0, VPFIT_DAMPING)[0] / exact == pytest.approx(299792.458 / 3e5, rel=1e-5)


SILICON = """   *
si4c4.txt  1  4178.0 4185.0
si4c4.txt  1  4641.0 4648.0
   *
 C IV  13.4  2.00001aa  9.5ba 4.66 0.0E0
 SiIV  12.9  2.00001AA  6.5BA 4.66 0.0E0
"""


def test_vpfit_derivatives_option(work, reference_cases):
    """VPFIT's treatment of tied widths underestimates the error; the default agrees with a chi-squared scan."""
    (work / "si4c4.txt").write_text((reference_cases / "si4c4.txt").read_text())
    (work / "fort.13").write_text(SILICON)
    start = read_start("fort.13")[0]
    default = fit(start, Setup.load("setup.dat")).result
    (work / "setup.dat").write_text((work / "setup.dat").read_text() + "vpfitderivs\n")
    same = fit(start, Setup.load("setup.dat")).result
    assert same.components[0].eb == pytest.approx(0.06014, rel=5e-3)
    assert default.components[0].eb > 1.15 * same.components[0].eb
    assert default.chi2 <= same.chi2 * (1 + 1e-6)


def test_scale_options_do_not_change_the_fit(work):
    first = fit(read_start("fort.13")[0], Setup.load("setup.dat")).result
    (work / "setup.dat").write_text((work / "setup.dat").read_text() + "internal lognscale 0.1\nabsigp 3.0\n")
    setup = Setup.load("setup.dat")
    assert setup.lognscale == 0.1 and setup.absigp == 3.0 and not setup.unknown
    second = fit(read_start("fort.13")[0], setup).result
    for a, b in zip(first.components, second.components):
        assert abs(a.N - b.N) < 0.02 * a.eN
        assert a.eN == pytest.approx(b.eN, rel=0.02)


def test_distortion_pattern(tmp_path):
    path = tmp_path / "arms"
    path.write_text("3000 4000 5000 1.0\n4000 4600 5000 3.0\n")
    offset = distortion_offset(read_distortion(str(path)), np.array([3500.0, 4500.0, 6000.0]))
    assert offset == pytest.approx([-500.0, (500.0 - 300.0) / 4, 0.0])
    path.write_text("3000 4000 5000 -1.0\n")
    with pytest.raises(ValueError, match="negative"):
        read_distortion(str(path))


def test_distortion_slope_is_recovered(work):
    """Stretch the wavelengths by a known velocity slope, and fit it."""
    slope, centre = 0.4, 4645.0
    rows = np.loadtxt("civ.txt", skiprows=1)
    rows[:, 0] *= 1 + slope * (rows[:, 0] - centre) / 299792.458
    with open("civ.txt", "w") as out:
        out.write("RESVEL 6.6\n")
        np.savetxt(out, rows, fmt="%.7f")
    (work / "arm").write_text(f"4000 {centre} 5000 1.0\n")
    setup = (work / "setup.dat").read_text()
    # the option alone changes nothing, as in VPFIT
    (work / "setup.dat").write_text(setup + "distortion 0.001 arm\n")
    plain = fit(read_start("fort.13")[0], Setup.load("setup.dat")).result
    (work / "setup.dat").write_text(setup)
    assert fit(read_start("fort.13")[0], Setup.load("setup.dat")).result.chi2 == pytest.approx(plain.chi2, rel=1e-9)
    (work / "setup.dat").write_text(setup + "distortion 0.001 arm\n")
    (work / "fort.13").write_text((work / "fort.13").read_text() + " ~~  0.0  2.0SZ  0.0SB\n")
    result = fit(read_start("fort.13")[0], Setup.load("setup.dat")).result
    found = result.components[-1]
    assert found.kind == "distort"
    assert abs(found.N - slope) < 4 * found.eN and found.eN < 0.2
    assert result.chi2 < plain.chi2


@pytest.mark.parametrize("version", [1, 2])
def test_iraf_images(tmp_path, version):
    data = np.arange(12.0).reshape(3, 4) + 1
    header = fits.Header({"CRVAL1": 4000.0, "CDELT1": 0.5, "CRPIX1": 1.0, "RESVEL": 6.6})
    path = write_imh(tmp_path / "a.imh", data, header, version)
    back, cards = read_imh(path)
    np.testing.assert_array_equal(back, data)
    assert cards["CRVAL1"] == 4000.0
    write_imh(tmp_path / "a.sig.imh", data / 10, header, version)
    spec = load_spectrum(str(path), 2)
    np.testing.assert_allclose(spec.flux, data[1])
    np.testing.assert_allclose(spec.err, data[1] / 10, rtol=1e-6)
    np.testing.assert_allclose(spec.wave, 4000 + 0.5 * np.arange(4))
    assert spec.resolution.vfwhm == 6.6
    (tmp_path / "bad.imh").write_bytes(b"nothing")
    with pytest.raises(ValueError, match="not an IRAF"):
        read_imh(tmp_path / "bad.imh")


def program(replies=()):
    waiting = iter(replies)
    printed: list[str] = []
    run = Rdgen(prompt=lambda _text: next(waiting, ""), out=printed.append)
    run.execute("rd civ.txt")
    return run, printed


def test_rdgen_rules(work):
    raw = np.loadtxt("civ.txt", skiprows=1)[:, 1]
    run, _ = program()
    run.execute("bd 100 102")
    assert run.data.flux[99] == pytest.approx(raw[98] + (raw[102] - raw[98]) / 4)
    run.execute("db")
    np.testing.assert_allclose(run.data.flux[99:102], raw[98])
    run, _ = program()
    run.execute("sm 4")  # even widths are rounded up
    assert run.data.flux[100] == pytest.approx(raw[98:103].mean())
    np.testing.assert_allclose(run.data.err, 0.02)
    run, _ = program()
    run.data.cont = np.full(len(raw), 0.25)
    run.execute("dc 0.5")
    np.testing.assert_allclose(run.data.flux, raw / 0.5)
    assert not run.data.good.any()
    run, printed = program()
    run.execute("tm 4644.2 4645.2")
    assert "0.2327049926" in printed[-1] and "0.0038490018" in printed[-1]


def test_black_body_and_velocity(work):
    run, _ = program(["K 10", "10000", ""])
    run.execute("bb")
    np.testing.assert_allclose(run.data.flux[[0, -1]], [301.459, 301.880], rtol=2e-4)
    run, _ = program()
    run.data.wave = np.linspace(-1000, 1000, len(run.data))
    run.execute("vw 1215.67")
    assert run.data.wave[0] == pytest.approx(1215.67 * np.sqrt((1 - 1000 / 299792.458) / (1 + 1000 / 299792.458)))


def test_running_quantile():
    values = np.random.default_rng(3).normal(size=60)
    middle = running_quantile(values, 3, 0.5)
    assert middle[20] == np.median(values[17:24])
    assert (running_quantile(values, 3, 0.2) <= middle).all()


def test_transmission_and_metal_list(work):
    (work / "in.26").write_text(" C IV 2.00001 0 9.0 0 13.2 0 0 !\n")
    run, printed = program()
    run.execute("tf fort.13")
    assert "taueff" in printed[-1] and "2  ions marked" in printed[-3]
    run.execute("gm in.26")
    assert (work / "tempmet.junk").read_text() == "pp z   2.000010\npg\n"
    assert sum("C IV" in line for line in printed) == 2


SUMMARY = """%% civ.txt  1  4642.0000  4648.0000 ! 1
! Stats:   4     1.0286775  284  278  0.358  0  AICc:     298.28
 C IV     2.3000000    0.0000027     8.161      0.304  13.3086    0.0183  0 !
 H I      2.8210000    0.0000027    20.161      0.304  15.3086    0.0183  0 !
 H I      1.9000000    0.0000027    30.161      0.304  13.7086    0.0183  0 !
"""


def test_chisum26(tmp_path):
    (tmp_path / "new").write_text(SUMMARY + SUMMARY)
    total = chisum26(str(tmp_path / "new"))
    assert (total.count, total.dof) == (2, 556)
    assert total.chi2 == pytest.approx(2 * 278 * 1.0286775)
    (tmp_path / "old").write_text(" HI " + " ".join(str(i) for i in range(2, 13)) + "\n")
    old = chisum26(str(tmp_path / "old"))
    assert (old.chi2, old.dof, old.count) == (120.0, 12.0, 1)


def test_ginsert_and_rhedit(tmp_path):
    (tmp_path / "a").write_text("1\n2\n")
    assert ginsert(str(tmp_path / "a"), ["x", "y"], str(tmp_path / "b")) == 2
    assert (tmp_path / "b").read_text() == "1\nx\ny\n2\nx\ny\n"
    name = tmp_path / "s.fits"
    fits.PrimaryHDU(np.arange(4.0)).writeto(name)
    rhedit(f"{name} OBJECT Test")
    assert fits.getheader(name)["OBJECT"] == "Test"
    assert "OBJECT" in rhedit(str(name))
    rhedit(f"{name} OBJECT x d")
    assert "OBJECT" not in fits.getheader(name)
    with pytest.raises(ValueError, match="file name"):
        rhedit("")


TABLE = """       line   mean   error peak(vac)
 abs    1  4644.709  0.005  4644.61  0.2493 0.0040 6.311E+01 0.039 1.007 0.291 1437.8 40.00 4644.30 4645.34 0.28
 abs    2  4645.900  0.007  4645.32  0.1458 0.0038 3.835E+01 0.039 0.931 0.297  534.4 21.35 4645.60 4646.20 0.32
 abs    3  4660.000  0.007  4660.02  0.0158 0.0038 4.235E+00 0.039 0.931 0.297  534.4  2.35 4659.80 4660.20 0.32
"""


def test_gen_vpin(tmp_path):
    (tmp_path / "fort.9").write_text(TABLE)
    out = tmp_path / "vpin.dat"
    regions = gen_vpin("civ.txt", str(tmp_path / "fort.9"), str(out), reverse=False)
    assert regions == [pytest.approx((4643.52, 4646.98)), pytest.approx((4659.02, 4660.98))]
    assert out.read_text().startswith(" %% civ.txt  1")
    assert len(gen_vpin("civ.txt", str(tmp_path / "fort.9"), str(out), prob=1.0)) == 1


def test_tabsort_and_flgen(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    (tmp_path / "f.26").write_text(SUMMARY)
    assert tabsort(["f.26"], "out") == (3, 2)
    assert [float(r.split()[2]) for r in (tmp_path / "out").read_text().splitlines()] == [1.9, 2.3, 2.821]
    assert tabsort(["f.26"], "out", logn=(13.5, 0), drop=["CIV"], z=(2.0, 3.0)) == (1, 1)
    names = flgen("f.26", threshold=14.5)
    assert names == ["fl001.13"]
    regions = read_start("fl001.13")[0].regions
    assert len(regions) > 2 and regions[1].low == pytest.approx(4642 * 1025.7223 / 1215.6701, abs=0.01)
    assert not flgen("f.26", threshold=16)


def test_atomtab(tmp_path):
    (tmp_path / "atom").write_text(
        "C IV  1548.204  0.189900  2.642E8  12.011  222.0 note\nC IV  1550.781 0.094750  2.628E8  12.011\n! end\n"
    )
    (tmp_path / "new").write_text(" wave ion\n 1550.7700  CIV 1550  0.095220\n 1300.0 CIV 1300 0.1\n")
    changed = atomtab(str(tmp_path / "atom"), str(tmp_path / "new"), str(tmp_path / "out"))
    assert len(changed) == 1
    lines = [x for x in AtomTable.load(str(tmp_path / "out")).ion("C", "IV")]
    assert [(x.wave, x.f) for x in lines] == [(1548.204, 0.1899), (1550.77, 0.09522)]
    assert lines[1].gamma == 2.628e8
