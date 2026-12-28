"""Browser interface: choose regions and lines on a zoomable plot, fit, inspect, save."""

from __future__ import annotations

import base64
import binascii
import tempfile
from pathlib import Path
from typing import Any

import dash
from dash import Input, Output, State, dash_table, dcc, html, no_update

from .api import Fit, fit
from .atomdata import AtomTable, ion_name, split_ion
from .autofit import FitOptions
from .cursor import estimate_line
from .report import region_figure, spectrum_figure
from .setupfile import Setup
from .spectrum import Spectrum, load_spectrum
from .startfile import Component, FitSet, RegionSpec, read_start

LINE_FIELDS = ("ion", "logN", "z", "b")
FLAGS = {"logN": "tN", "z": "tz", "b": "tb"}


def components_to_rows(comps: list[Component]) -> list[dict[str, str]]:
    """Table rows, with tie and fix flags kept as suffixes of the values."""
    return [
        {"ion": ion_name(*c.ion).strip(), "logN": f"{c.N:.5f}{c.tN}", "z": f"{c.z:.8f}{c.tz}", "b": f"{c.b:.4f}{c.tb}"}
        for c in comps
    ]


def rows_to_components(rows: list[dict[str, Any]]) -> list[Component]:
    """Components from edited table rows. Incomplete rows are ignored."""
    from .startfile import tagged

    comps = []
    for row in rows or []:
        if not all(str(row.get(k) or "").strip() for k in LINE_FIELDS):
            continue
        element, level = split_ion(str(row["ion"]).replace(" ", ""))
        values = {k: tagged(str(row[k]).strip()) for k in FLAGS}
        comps.append(
            Component(
                element,
                level,
                values["logN"][0],
                values["z"][0],
                values["b"][0],
                tN=values["logN"][1],
                tz=values["z"][1],
                tb=values["b"][1],
            )
        )
    return comps


def rows_to_regions(rows: list[dict[str, Any]], filename: str, fwhm: float | None) -> list[RegionSpec]:
    options = {"vfwhm": f"{fwhm:g}"} if fwhm else {}
    specs = []
    for row in rows or []:
        if row.get("low") in (None, "") or row.get("high") in (None, ""):
            continue
        low, high = sorted((float(row["low"]), float(row["high"])))
        specs.append(RegionSpec(filename, 1, low, high, dict(options)))
    return specs


def run_fit(
    spec_path: str,
    regions: list[dict],
    lines: list[dict],
    fwhm: float | None,
    add: bool,
    prob: float,
    setup: Setup,
    table: AtomTable,
) -> Fit:
    """The numerical work behind the Fit button; identical to the command line."""
    fitset = FitSet(rows_to_regions(regions, spec_path, fwhm), rows_to_components(lines))
    if not fitset.regions:
        raise ValueError("choose at least one region: drag across the spectrum")
    return fit(fitset, setup, table, FitOptions(add=add, prob=prob))


def _uploaded(contents: str, name: str) -> str:
    """Save an uploaded file to a private temporary folder; return its path."""
    folder = Path(tempfile.mkdtemp(prefix="pyvpfit-"))
    path = folder / Path(name.replace("\\", "/")).name
    path.write_bytes(base64.b64decode(contents.split(",", 1)[1]))
    return str(path)


def _table(name: str, columns: list[tuple[str, str]], rows: list[dict]) -> Any:
    return dash_table.DataTable(
        id=name,
        columns=[{"id": i, "name": n} for i, n in columns],
        data=rows,
        editable=True,
        row_deletable=True,
        style_cell={"fontFamily": "inherit", "fontSize": 14, "padding": "4px 8px", "textAlign": "right"},
        style_header={"fontWeight": 600, "backgroundColor": "#f9f9f9"},
    )


def create_app(
    spectrum: str | None = None, start: str | None = None, setup: Setup | None = None, table: AtomTable | None = None
) -> dash.Dash:
    """Build the application, optionally with a spectrum or start file loaded."""
    setup, table = setup or Setup.load(), table or AtomTable.load()
    regions: list[dict] = []
    lines: list[dict] = []
    fwhm = None
    if start:
        first = read_start(start, setup.novars)[0]
        spectrum = spectrum or first.regions[0].filename
        regions = [{"low": r.low, "high": r.high} for r in first.regions if r.filename == first.regions[0].filename]
        lines = components_to_rows([c for c in first.components if c.kind == "line"])
        fwhm = float(first.regions[0].options["vfwhm"]) if "vfwhm" in first.regions[0].options else None
    choices = [
        {"label": f"{ion_name(x.element, x.level)} {x.wave:.2f}", "value": f"{x.element}|{x.level}|{x.wave}"}
        for x in table.lines
        if x.f > 1e-3 and x.element != "??"
    ]
    lya = table.nearest("H", "I", 1215.67)
    label = {"display": "flex", "gap": "6px", "alignItems": "center"}
    app = dash.Dash("pyvpfit", title="pyvpfit", update_title="pyvpfit: working…")
    app.layout = html.Main(
        style={
            "fontFamily": "system-ui, sans-serif",
            "maxWidth": "1180px",
            "margin": "0 auto",
            "padding": "12px",
            "color": "#191919",
        },
        children=[
            html.H1("pyvpfit", style={"fontSize": 22, "margin": "4px 0 10px"}),
            dcc.Store(id="path", data=spectrum),
            html.Div(
                style={"display": "flex", "gap": "16px", "flexWrap": "wrap", "alignItems": "center"},
                children=[
                    dcc.Upload(html.Button("Open spectrum"), id="upload"),
                    html.Span(id="filename"),
                    html.Label(
                        [
                            "FWHM (km/s)",
                            dcc.Input(id="fwhm", type="number", value=fwhm, min=0, step="any", style={"width": 80}),
                        ],
                        style=label,
                    ),
                    dcc.RadioItems(
                        id="mode",
                        value="region",
                        inline=True,
                        options=[
                            {"label": " Drag to add a region", "value": "region"},
                            {"label": " Click to add a line", "value": "line"},
                            {"label": " Zoom", "value": "zoom"},
                        ],
                    ),
                    dcc.Dropdown(
                        id="ion",
                        options=choices,
                        value=f"{lya.element}|{lya.level}|{lya.wave}",
                        clearable=False,
                        style={"width": 200},
                    ),
                ],
            ),
            dcc.Graph(id="plot", config={"displaylogo": False}),
            html.Div(
                style={"display": "grid", "gridTemplateColumns": "minmax(220px,1fr) minmax(380px,2fr)", "gap": "20px"},
                children=[
                    html.Section(
                        [
                            html.H2("Regions", style={"fontSize": 16}),
                            _table("regions", [("low", "from (Å)"), ("high", "to (Å)")], regions),
                        ]
                    ),
                    html.Section(
                        [
                            html.H2("Lines", style={"fontSize": 16}),
                            _table("lines", [("ion", "ion"), ("logN", "log N"), ("z", "z"), ("b", "b (km/s)")], lines),
                            html.Small("Values may carry flags: an upper-case letter fixes, matching aa and AA tie."),
                        ]
                    ),
                ],
            ),
            html.Div(
                style={
                    "display": "flex",
                    "gap": "14px",
                    "alignItems": "center",
                    "margin": "14px 0",
                    "flexWrap": "wrap",
                },
                children=[
                    html.Button("Fit", id="fit", style={"fontWeight": 600, "padding": "6px 22px"}),
                    dcc.Checklist(
                        id="add", options=[{"label": " add lines until probability exceeds", "value": "add"}], value=[]
                    ),
                    dcc.Input(id="prob", type="number", value=0.01, min=0, max=1, step="any", style={"width": 80}),
                    html.Button("Save start file", id="save13"),
                    html.Button("Save results", id="save26"),
                    dcc.Download(id="download13"),
                    dcc.Download(id="download26"),
                ],
            ),
            html.P(id="message", role="status"),
            dcc.Loading(html.Div(id="results")),
            dcc.Store(id="summary"),
        ],
    )
    _callbacks(app, setup, table)
    return app


def _callbacks(app: dash.Dash, setup: Setup, table: AtomTable) -> None:
    def spectrum_of(path: str) -> Spectrum:
        return load_spectrum(path)

    @app.callback(
        Output("path", "data"),
        Output("message", "children", allow_duplicate=True),
        Input("upload", "contents"),
        State("upload", "filename"),
        prevent_initial_call=True,
    )
    def upload(contents, name):
        if not contents:
            return no_update, no_update
        try:
            path = _uploaded(contents, name)
            load_spectrum(path)
        except (ValueError, OSError, IndexError, binascii.Error) as err:
            return no_update, f"Could not read {name}: {err}"
        return path, ""

    @app.callback(
        Output("plot", "figure"),
        Output("filename", "children"),
        Input("path", "data"),
        Input("regions", "data"),
        Input("lines", "data"),
        Input("mode", "value"),
    )
    def draw(path, regions, lines, mode):
        if not path:
            return {"layout": {"title": {"text": "Open a spectrum to begin"}, "height": 430}}, ""
        spec = spectrum_of(path)
        spans = [(r.low, r.high) for r in rows_to_regions(regions, path, None)]
        marks = []
        for i, c in enumerate(rows_to_components(lines), 1):
            if c.ion in table:
                marks += [
                    (x.wave * (1 + c.z), f"{i} {ion_name(*c.ion)}")
                    for x in table.ion(*c.ion)
                    if x.f > 1e-3 and spec.wave[0] < x.wave * (1 + c.z) < spec.wave[-1]
                ]
        figure = spectrum_figure(spec, spans, marks)
        figure.update_layout(
            dragmode="select" if mode == "region" else "zoom", uirevision=path, selectdirection="h", clickmode="event"
        )
        return figure, Path(path).name

    @app.callback(
        Output("regions", "data"),
        Input("plot", "selectedData"),
        State("mode", "value"),
        State("regions", "data"),
        prevent_initial_call=True,
    )
    def add_region(selected, mode, rows):
        if mode != "region" or not selected or "x" not in (selected.get("range") or {}):
            return no_update
        low, high = sorted(selected["range"]["x"])
        return (rows or []) + [{"low": round(low, 4), "high": round(high, 4)}]

    @app.callback(
        Output("lines", "data"),
        Input("plot", "clickData"),
        State("mode", "value"),
        State("ion", "value"),
        State("path", "data"),
        State("lines", "data"),
        prevent_initial_call=True,
    )
    def add_line(click, mode, ion, path, rows):
        if mode != "line" or not click or not path:
            return no_update
        element, level, wave = ion.split("|")
        line = table.nearest(element, level, float(wave))
        observed = float(click["points"][0]["x"])
        logn, b = estimate_line(spectrum_of(path), line, observed)
        return (rows or []) + components_to_rows([Component(element, level, logn, observed / line.wave - 1, b)])

    @app.callback(
        Output("results", "children"),
        Output("summary", "data"),
        Output("message", "children"),
        Input("fit", "n_clicks"),
        State("path", "data"),
        State("regions", "data"),
        State("lines", "data"),
        State("fwhm", "value"),
        State("add", "value"),
        State("prob", "value"),
        prevent_initial_call=True,
    )
    def do_fit(_clicks, path, regions, lines, fwhm, add, prob):
        if not path:
            return no_update, no_update, "Open a spectrum first."
        try:
            done = run_fit(path, regions, lines, fwhm, bool(add), prob or 0.01, setup, table)
        except (ValueError, KeyError, OSError) as err:
            return no_update, no_update, f"Fit not possible: {err}"
        r = done.result
        figures = [dcc.Graph(figure=region_figure(done, i)) for i in range(len(done.fitset.regions))]
        message = (
            f"χ²/ν = {r.reduced:.5f}, ν = {r.dof}, probability {r.prob:.3f}, AICc {r.aicc:.2f}, "
            f"{len(r.components)} components, {r.iterations} iterations"
        )
        return figures + [html.Pre(done.summary(), style={"overflowX": "auto"})], done.summary(), message

    @app.callback(
        Output("download13", "data"),
        Input("save13", "n_clicks"),
        State("path", "data"),
        State("regions", "data"),
        State("lines", "data"),
        State("fwhm", "value"),
        prevent_initial_call=True,
    )
    def save_start(_clicks, path, regions, lines, fwhm):
        from .output import start13_text

        if not path:
            return no_update
        specs = rows_to_regions(regions, Path(path).name, fwhm)
        return {"content": start13_text(specs, rows_to_components(lines), setup), "filename": "fort.13"}

    @app.callback(
        Output("download26", "data"), Input("save26", "n_clicks"), State("summary", "data"), prevent_initial_call=True
    )
    def save_results(_clicks, summary):
        return {"content": summary, "filename": "fort.26"} if summary else no_update


def serve(spectrum: str | None = None, start: str | None = None, port: int = 8050, browser: bool = True) -> None:
    """Run the interface on this computer only (127.0.0.1)."""
    import threading
    import webbrowser

    app = create_app(spectrum, start)
    if browser:
        threading.Timer(1.0, webbrowser.open, args=[f"http://127.0.0.1:{port}/"]).start()
    app.run(host="127.0.0.1", port=port, debug=False)


def notebook(spectrum: str | None = None, start: str | None = None, port: int = 8050, height: int = 900) -> None:
    """Show the interface inside a Jupyter notebook that runs on this computer."""
    create_app(spectrum, start).run(
        host="127.0.0.1", port=port, debug=False, jupyter_mode="inline", jupyter_height=height
    )
