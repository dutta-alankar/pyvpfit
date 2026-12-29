"""Light and dark plots."""

import matplotlib.pyplot as plt
import pytest

from pyvpfit import Setup, cli, commands, fit_file, load_spectrum, rdgen
from pyvpfit.plotting import PlotState
from pyvpfit.report import html_report, spectrum_figure
from pyvpfit.theme import THEMES, theme_name

LIGHT, DARK = THEMES["light"], THEMES["dark"]


def test_choice_of_theme(monkeypatch):
    monkeypatch.delenv("PYVPFIT_THEME", raising=False)
    assert theme_name() == "light" and theme_name("Dark") == "dark"
    monkeypatch.setenv("PYVPFIT_THEME", "dark")
    assert theme_name() == "dark" and theme_name("light") == "light" and PlotState().theme == "dark"
    with pytest.raises(ValueError, match="light or dark"):
        theme_name("blue")


def test_colours_correspond():
    """The browser interface swaps colours one for one, so none may be ambiguous."""
    for one, other in ((LIGHT, DARK), (DARK, LIGHT)):
        pairs = {(vars(one)[k], vars(other)[k]) for k in vars(one) if k != "indices"}
        assert len({a for a, _ in pairs}) == len(pairs)
    assert len(LIGHT.indices) == len(DARK.indices) == 16


def test_interactive_plots(work):
    done = fit_file("fort.13", Setup.load())[0]
    light, dark = done.plot(), done.plot(theme="dark")
    assert (light.layout.paper_bgcolor, dark.layout.paper_bgcolor) == (LIGHT.paper, DARK.paper)
    assert all((a.y == b.y).all() or (a.y != a.y).any() for a, b in zip(light.data, dark.data))
    assert spectrum_figure(load_spectrum("civ.txt"), theme="dark").layout.plot_bgcolor == DARK.paper
    page = html_report([done], "dark.html", offline=False, theme="dark").read_text(encoding="utf-8")
    assert 'data-start="dark" data-theme="dark"' in page and f'"paper_bgcolor":"{DARK.paper}"' in page


def test_report_can_switch(work, monkeypatch):
    monkeypatch.delenv("PYVPFIT_THEME", raising=False)
    done = fit_file("fort.13", Setup.load())[0]
    page = html_report([done], "r.html", offline=False).read_text(encoding="utf-8")
    assert '<html lang="en" data-start="system">' in page and page.count('type="radio"') == 3
    assert f'"paper_bgcolor":"{LIGHT.paper}"' in page
    assert f'"paper": "{DARK.paper}"' in page and "themes = THEMES" not in page
    monkeypatch.setenv("PYVPFIT_THEME", "dark")
    assert 'data-start="dark"' in html_report([done], "r.html", offline=False).read_text(encoding="utf-8")
    page = html_report([done], "r.html", offline=False, theme="system").read_text(encoding="utf-8")
    assert 'data-start="system"' in page
    with pytest.raises(ValueError, match="light or dark"):
        html_report([done], "r.html", theme="blue")


def test_commands(work, monkeypatch):
    monkeypatch.delenv("PYVPFIT_THEME", raising=False)
    assert commands.run(["fit", "fort.13", "-q", "--html", "r.html", "--theme", "dark"]) == 0
    assert 'data-start="dark"' in (work / "r.html").read_text(encoding="utf-8")
    assert commands.run(["view", "civ.txt", "-o", "v.html", "--theme", "dark"]) == 0
    page = (work / "v.html").read_text(encoding="utf-8")
    assert 'data-start="dark"' in page and f'"paper_bgcolor":"{DARK.paper}"' in page
    for extra in ([], ["--stack", "hiion", "-z", "2"]):
        assert commands.run(["view", "civ.txt", "-o", "v.html", *extra]) == 0
        page = (work / "v.html").read_text(encoding="utf-8")
        assert 'data-start="system"' in page and f'"paper_bgcolor":"{LIGHT.paper}"' in page


def test_plot_command(work):
    state, said = PlotState(), []
    fig, ax = plt.subplots()
    for name, colours in (("dark", DARK), ("light", LIGHT)):
        state.command(f"th {name}", None, None)
        ax.clear()
        state.draw(ax, load_spectrum("civ.txt"))
        assert plt.matplotlib.colors.same_color(fig.get_facecolor(), colours.paper)
        assert plt.matplotlib.colors.same_color(ax.xaxis.label.get_color(), colours.indices[1])
    state.command("th blue", None, None, said.append)
    assert state.theme == "light" and "light or dark" in said[0]
    plt.close(fig)


def test_unknown_theme_is_reported(work, monkeypatch, capsys):
    monkeypatch.setenv("PYVPFIT_THEME", "blue")
    assert cli.main([]) == 1
    assert "choose light or dark" in capsys.readouterr().err
    assert rdgen.main([]) == 1
    assert "choose light or dark" in capsys.readouterr().err
