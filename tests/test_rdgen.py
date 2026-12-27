import numpy as np
import pytest

from pyvpfit import AtomTable, load_spectrum
from pyvpfit.cursor import Cursor
from pyvpfit.rdgen import COMMANDS, Rdgen, extinction_curve, main, resample
from pyvpfit.startfile import read_start
from pyvpfit.tools import autovpin, bintofits_main, hedit, lyregset

LINES = " C IV 2.00001 0 9.0 0 13.2 0 0 !\n C IV 2.00022 0 10.0 0 12.8 0 0 !\n"


@pytest.fixture
def program(work):
    """An RDGEN session with the spectrum loaded, and scripted answers to prompts."""
    (work / "in.26").write_text(LINES)
    answers, output = [], []
    session = Rdgen(prompt=lambda _text: answers.pop(0) if answers else "", out=output.append)
    session.execute("rd civ.txt")

    def run(command, *replies):
        answers[:] = replies
        output.clear()
        session.execute(command)
        return "\n".join(output)

    session.run = run
    return session


def test_every_listed_command_exists():
    for key in COMMANDS:
        name = {"<": "redirect", "d+": "dplus"}.get(key, key)
        assert hasattr(Rdgen, "do_" + name), key


def test_arithmetic(program):
    s = program.spec.copy()
    program.run("dx 2")
    np.testing.assert_allclose(program.spec.flux, 2 * s.flux)
    program.run("dc")
    np.testing.assert_allclose(program.spec.flux, s.flux)
    program.run("d+ 1")
    program.run("dm d=d-c")
    np.testing.assert_allclose(program.spec.flux, s.flux - 1)
    program.run("cy cw")
    np.testing.assert_allclose(program.spec.flux, 2)
    assert not program.spec.err.any()


def test_store_and_recall(program):
    before = program.spec.flux.copy()
    program.run("st")
    program.run("dx 3")
    program.run("sw")
    np.testing.assert_allclose(program.spec.flux, before)
    program.run("rc")
    np.testing.assert_allclose(program.spec.flux, 3 * before)


def test_errors(program):
    program.run("me", "", "y")
    s = program.spec
    np.testing.assert_allclose(s.err, 0.02 * (1 + 15 * np.clip(1 - s.flux, 0, 1) ** 4) ** 0.25)
    program.run("bd 5 7")
    assert np.flatnonzero(~program.spec.good).tolist() == [4, 5, 6]
    program.run("ie")
    assert (program.spec.err > 0).all()
    program.run("em 2", "n")
    assert "unchanged" in program.run("em 2", "n")


def test_absorption_measurements(program):
    # printed by the original RDGEN 12.3 for the same command
    values = [float(x) for x in program.run("ew 4644.2 4645.2").split()]
    assert values == pytest.approx([4644.7132, 0.24335924, 0.00402520], abs=1e-4)
    assert "2  lines found" in program.run("ab")
    assert "<13.360" in program.run("uc s", "0.16 6.6", "", "CIV 9.0 1.0 2.00001 CIV")
    assert "1548.2" in program.run("ul")


def test_profile_then_noise(program):
    program.run("gp s", "in.26", "6.6")
    k = np.abs(program.spec.wave - 4644.61).argmin()
    assert program.spec.cont[k] == pytest.approx(0.499, abs=0.005)
    program.run("no", "5", "50")
    s = program.spec
    assert np.std(s.flux - s.cont) == pytest.approx(0.02, rel=0.15)


def test_wavelengths(program):
    wave = program.spec.wave.copy()
    program.run("zr 2.0 n")
    np.testing.assert_allclose(program.spec.wave, wave / 3)
    program.run("zr 1.0 b")
    np.testing.assert_allclose(program.spec.wave, wave / 2)
    program.run("wa", "4000 0.1")
    assert program.spec.wave[0] == pytest.approx(4000.1)


def test_stack_and_search(program):
    out = program.run("zt", "1.99 0.00001 2.01", "", "5 4", "pair.txt")
    assert "zt:" in out  # no such list yet
    with open("pair.txt", "w") as f:
        f.write("C IV 1548.2\nC IV 1550.8\n")
    out = program.run("zt", "1.99 0.00001 2.01", "", "5 4", "pair.txt")
    assert float(out.split("z =")[1].split()[0]) == pytest.approx(2.0, abs=3e-4)
    assert "2  systems" in program.run("sz", "in.26")


def test_files_and_plots(program, work):
    program.run("wr out.fits UV")
    np.testing.assert_allclose(load_spectrum("out").flux, program.spec.flux)
    program.run("pl", "wl 4642", "wh 4650", "co", "pg plot.png/png", "")
    assert (work / "plot.png").stat().st_size > 5000
    program.run("pc")
    program.run("pl", "as", "")
    assert (work / "fort.17").is_file()
    program.run("tp hiion 2.0")
    assert "Not recognized" in program.run("xyz")
    assert "dx:" in program.run("dx")  # a missing argument is reported, not fatal


def test_program_from_a_script(work, replies, capsys):
    replies("rd civ.txt\nsm 5\nwt out.asc\nex\n")
    assert main([]) == 0
    assert len(np.loadtxt("out.asc")) == 700


def test_cursor_keys(work):
    spec, table, said = load_spectrum("civ.txt"), AtomTable.load(), []
    answers = iter(["1", "1"])
    c = Cursor(spec, table, out=said.append, choose=lambda _t: next(answers), record="guess.dat",
               lists=[("c4", table.ion("C", "IV"))])  # fmt: skip
    c.key("b", 4642.0, 0.5)
    c.key("b", 4648.0, 0.5)
    c.line = table.nearest("C", "IV", 1548.2)
    c.key("l", 4644.61, 0.5)
    start = read_start("guess.dat")[0]
    assert start.regions[0].high == 4648.0
    assert start.components[0].z == pytest.approx(2.0, abs=1e-4)
    assert pytest.approx(13.45, abs=0.15) == start.components[0].N
    c.key("v", 4644.61, 0.5)
    assert c.zref == pytest.approx(2.0, abs=1e-4) and c.state.velocity
    c.key("-", -100.0, 0.5, c.line)
    c.key("-", 100.0, 0.5, c.line)
    assert not spec.good.all()
    c.key("q", 0, 0)
    assert c.done


def test_tools(program, work):
    program.run("ab")
    regions = autovpin("civ.txt", "fort.9", reverse=False)
    assert len(regions) == 2 and regions[0][0] < 4644.3 < regions[0][1]
    assert len(read_start("vpin.dat")[0].regions) == 2
    (work / "lya.26").write_text("%% q.txt 1 4600 4640\n H I 2.8 0 25 0 14.5 0 0 !\n")
    assert lyregset("lya.26") == 1
    assert read_start("fort.17")[0].regions[1].low == pytest.approx(4600 * 1025.7223 / 1215.6701, abs=0.01)
    program.run("wr h.fits")
    hedit("h", "RESVEL", "7.5")
    assert load_spectrum("h").resolution.vfwhm == 7.5
    assert "RESVEL" in hedit("h")
    assert bintofits_main(["civ.txt", "conv"]) == 0


def test_resample_conserves_flux():
    from pyvpfit import Spectrum

    spec = Spectrum(np.arange(100.0) + 1000, np.random.default_rng(0).normal(5, 1, 100), np.ones(100))
    grid = np.arange(1001.5, 1097.5, 3.0)
    flux, err = resample(spec, grid)
    assert flux.sum() * 3 == pytest.approx(spec.flux[0:].sum(), rel=0.05)
    assert err[5] == pytest.approx(1 / np.sqrt(3), rel=0.01)


def test_extinction_curve():
    assert extinction_curve(np.array([0.5495]))[0] == pytest.approx(1.0, abs=0.01)
    assert extinction_curve(np.array([0.44]))[0] == pytest.approx(1.32, abs=0.02)
