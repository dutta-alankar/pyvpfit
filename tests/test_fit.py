"""Fits compared with stored results of the original VPFIT 12.4, and the user interfaces."""

import numpy as np
import pytest

from pyvpfit import FitOptions, Setup, cli, fit_file, load_spectrum
from pyvpfit.cli import main
from pyvpfit.gui import components_to_rows, create_app, rows_to_components, run_fit
from pyvpfit.report import html_report, region_figure, velocity_figure

# (z, error, b, error, log N, error) from VPFIT 12.4 for the start file in conftest.py
ORIGINAL = [
    (2.0000011960, 0.0000026944, 8.16116, 0.30395, 13.308647, 0.018284),
    (2.0001989281, 0.0000123154, 12.30510, 1.41117, 12.872396, 0.049708),
]


def check(components):
    assert len(components) == 2
    for c, (z, ez, b, eb, n, en) in zip(sorted(components, key=lambda c: c.z), ORIGINAL):
        assert abs(c.z - z) < 0.01 * ez and abs(c.b - b) < 0.01 * eb and abs(c.N - n) < 0.01 * en
        assert (c.ez, c.eb, c.eN) == pytest.approx((ez, eb, en), rel=2e-3)


def test_matches_original(work):
    result = fit_file("fort.13")[0].result
    check(result.components)
    assert result.reduced == pytest.approx(1.0286738, rel=1e-5)
    assert (result.npix, result.dof) == (284, 278)
    assert result.runs == pytest.approx(0.82923, abs=2e-4)
    assert result.ks_prob == pytest.approx(0.27244, abs=1e-3)
    assert [r.maxdev for r in result.regions] == pytest.approx([0.8448, 0.8007], abs=2e-4)


def test_adds_missing_line(work):
    text = (work / "fort.13").read_text().splitlines()
    (work / "one.13").write_text("\n".join(text[:4] + [" C IV 13.4 2.00005 12.0"]) + "\n")
    done = fit_file("one.13", options=FitOptions(add=True))[0]
    assert done.good
    check(done.result.components)


def test_guesses_when_no_lines_given(work):
    (work / "none.13").write_text("%% civ.txt 1 4642.0 4648.0\n\n")
    done = fit_file("none.13", options=FitOptions(add=True))[0]
    assert done.good and len(done.result.components) == 2


def test_fixed_values_stay_fixed(work):
    text = (work / "fort.13").read_text().replace("2.00001 ", "2.00001F ")
    (work / "fixed.13").write_text(text)
    c = fit_file("fixed.13")[0].result.components[0]
    assert (c.z, c.ez) == (2.00001, 0.0)


def test_insignificant_line_is_dropped(work):
    with open(work / "fort.13", "a") as out:
        out.write(" Si II 12.0 2.2 5.0\n H I 7.9 2.82 0.2\n")
    result = fit_file("fort.13", Setup.load())[0].result
    assert result.dropped >= 1


def test_prompted_program(work, replies, capsys):
    replies("f\n\nfort.13\ny\n\n\nas\n1\nn\nn\n")
    assert main([]) == 0
    assert "statistics for whole fit" in capsys.readouterr().out
    check(fit_file("fort.26", evaluate_only=True)[0].result.components)
    assert (work / "vpfit_chunk001.txt").is_file() and list(work.glob("*.png"))


def test_interactive_setup(work, replies):
    replies("i\n\nciv.txt\nn\n4642 4648\nCIV 1548\n4644.61\nCIV 1548 12.8 10 2.00022\n\nn\nn\nn\n")
    assert main([]) == 0
    check_z = [c.z for c in fit_file("fort.26", evaluate_only=True)[0].result.components]
    assert check_z == pytest.approx([2.0, 2.0002], abs=1e-4)


def test_end_of_input_is_quiet(work, replies):
    replies("f\n")
    assert main([]) == 0


def test_fit_command(work, capsys):
    assert main(["fit", "fort.13", "-o", "new.26", "--html", "r.html", "-q"]) == 0
    page = (work / "r.html").read_text()
    assert "1.02868" in page and "plotly" in page.lower()
    assert main(["fit", "absent.13"]) == 1
    assert "absent.13" in capsys.readouterr().err


def test_view_command(work):
    assert main(["view", "civ.txt", "-o", "a.html"]) == 0
    assert main(["view", "civ.txt", "-o", "b.html", "--stack", "hiion", "-z", "2.0"]) == 0
    assert (work / "a.html").stat().st_size > 1000 and (work / "b.html").stat().st_size > 1000


def test_figures(work):
    done = fit_file("fort.13")[0]
    names = [t.name for t in region_figure(done, 0).data]
    assert {"data", "fit", "error", "residual"} <= set(names)
    small = html_report([done], "small.html", offline=False)
    assert small.stat().st_size < 1_000_000
    spec = load_spectrum("civ.txt")
    from pyvpfit import AtomTable

    assert len(velocity_figure(spec, AtomTable.load().ion("C", "IV"), 2.0).data) == 2


def test_browser_interface_gives_the_same_fit(work):
    regions = [{"low": 4642.0, "high": 4648.0}, {"low": 4650.0, "high": 4655.0}]
    lines = [
        {"ion": "C IV", "logN": "13.2", "z": "2.00001", "b": "9"},
        {"ion": "CIV", "logN": 12.8, "z": 2.00022, "b": 10},
    ]
    from pyvpfit import AtomTable

    done = run_fit("civ.txt", regions, lines, None, False, 0.01, Setup.load(), AtomTable.load())
    check(done.result.components)


def test_browser_table_keeps_flags():
    rows = [{"ion": "Si IV", "logN": "13.2", "z": "2.0aa", "b": "9.0F"}, {"ion": "", "logN": "", "z": "", "b": ""}]
    comps = rows_to_components(rows)
    assert len(comps) == 1 and comps[0].tz == "aa" and comps[0].tb == "F"
    assert components_to_rows(comps)[0]["z"].endswith("aa")


def test_browser_app_serves(work):
    app = create_app(start="fort.13")
    client = app.server.test_client()
    assert client.get("/").status_code == 200
    assert b"4642" in client.get("/_dash-layout").data
    body = {
        "output": "..results.children...summary.data...message.children..",
        "outputs": [{"id": "results", "property": "children"}, {"id": "summary", "property": "data"},
                    {"id": "message", "property": "children"}],
        "inputs": [{"id": "fit", "property": "n_clicks", "value": 1}],
        "changedPropIds": ["fit.n_clicks"],
        "state": [
            {"id": "path", "property": "data", "value": "civ.txt"},
            {"id": "regions", "property": "data", "value": [{"low": 4642, "high": 4648}]},
            {"id": "lines", "property": "data", "value": []},
            {"id": "fwhm", "property": "value", "value": None},
            {"id": "add", "property": "value", "value": ["add"]},
            {"id": "prob", "property": "value", "value": 0.01},
            {"id": "theme", "property": "data", "value": "dark"},
        ],
    }  # fmt: skip
    answer = client.post("/_dash-update-component", json=body)
    assert answer.status_code == 200 and "2 components" in answer.get_json()["response"]["message"]["children"]
    assert (
        answer.get_json()["response"]["results"]["children"][0]["props"]["figure"]["layout"]["paper_bgcolor"]
        == "#191919"
    )


def test_option_line():
    options = FitOptions()
    mode, _ = cli.parse_options("f ad 0.05 1e-5 zup 2.5 ecol 13 0.5 fixb 15", Setup(), options)
    assert mode == "f" and options.add and (options.prob, options.ks) == (0.05, 1e-5)
    assert (options.zup, options.ecol, options.fixb) == (2.5, (13.0, 0.5), 15.0)


def test_errors_scale_with_noise(work):
    spec = np.loadtxt("civ.txt", skiprows=1)
    spec[:, 2] *= 2
    np.savetxt("noisy.txt", spec, header="RESVEL 6.6", comments="")
    (work / "n.13").write_text((work / "fort.13").read_text().replace("civ.txt", "noisy.txt"))
    a, b = fit_file("fort.13")[0].result, fit_file("n.13")[0].result
    assert b.chi2 == pytest.approx(a.chi2 / 4, rel=1e-4)
    # errors are rescaled by the reduced chi-squared, so they do not change
    assert b.components[0].eN == pytest.approx(a.components[0].eN, rel=1e-3)
