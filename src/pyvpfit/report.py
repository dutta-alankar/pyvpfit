"""Interactive Plotly figures and self-contained HTML reports of finished fits."""

from __future__ import annotations

import html
from collections.abc import Sequence
from pathlib import Path

import numpy as np
import plotly.graph_objects as go
from plotly.subplots import make_subplots

from .api import Fit
from .atomdata import AtomTable, Line, ion_name
from .constants import C_KMS
from .spectrum import Spectrum
from .startfile import Component
from .theme import THEMES, Palette, page_theme, palette, theme_script

MAX_COMPONENT_CURVES = 40

#: Longest spectrum drawn without WebGL
SVG_LIMIT = 50_000


def _style(fig: go.Figure, height: int, p: Palette) -> go.Figure:
    fig.update_layout(
        template="none",
        paper_bgcolor=p.paper,
        plot_bgcolor=p.paper,
        height=height,
        hovermode="x unified",
        dragmode="zoom",
        font={"family": "system-ui, sans-serif", "size": 13, "color": p.ink},
        margin={"l": 70, "r": 20, "t": 50, "b": 50},
        legend={"orientation": "h", "y": 1.0, "yanchor": "bottom", "x": 1, "xanchor": "right"},
    )
    fig.update_xaxes(gridcolor=p.grid, zeroline=False, tickfont={"color": p.muted})
    fig.update_yaxes(gridcolor=p.grid, zeroline=False, tickfont={"color": p.muted})
    return fig


def region_figure(fit: Fit, index: int, components: bool = True, theme: str | None = None) -> go.Figure:
    """Data, fit, separate components and normalised residuals for one region."""
    p = palette(theme)
    region, stats = fit.result.model.regions[index], fit.result.regions[index]
    spec = fit.fitset.regions[index]
    wave = region.wave
    usable = region.spec.good[region.xlo : region.xhi + 1]
    data = np.where(usable, region.data, np.nan)
    fig = make_subplots(rows=2, cols=1, shared_xaxes=True, row_heights=[0.78, 0.22], vertical_spacing=0.04)
    fig.add_scatter(
        x=wave,
        y=data,
        name="data",
        line={"color": p.data, "width": 1.2, "shape": "hvh"},
        hovertemplate="%{y:.4g}",
        row=1,
        col=1,
    )
    fig.add_scatter(
        x=wave,
        y=np.where(usable, region.err, np.nan),
        name="error",
        line={"color": p.error, "width": 1},
        hovertemplate="%{y:.3g}",
        row=1,
        col=1,
    )
    values = fit.result.values
    lines = [(i, c) for i, c in enumerate(fit.result.components) if c.kind == "line"]
    if components and len(lines) <= MAX_COMPONENT_CURVES:
        shown = False
        for i, c in lines:
            curve = fit.result.model.region_flux(region, values, only=i, special=False)
            if np.ptp(curve / np.where(region.cont > 0, region.cont, 1)) < 1e-4:
                continue
            name = f"{i + 1}: {ion_name(*c.ion)} z={c.z:.6f}"
            fig.add_scatter(
                x=wave,
                y=curve,
                name="components",
                legendgroup="components",
                showlegend=not shown,
                line={"color": p.parts, "width": 1},
                text=[name] * len(wave),
                hovertemplate="%{text}<extra></extra>",
                hoverinfo="skip" if len(lines) > 8 else None,
                row=1,
                col=1,
            )
            shown = True
    fig.add_scatter(
        x=wave, y=stats.fit, name="fit", line={"color": p.total, "width": 2}, hovertemplate="%{y:.4g}", row=1, col=1
    )
    top = float(np.nanmax(np.where(usable, np.maximum(data, stats.fit), np.nan)))
    for observed, comp, _ in fit.result.model.ticks(region, values):
        fig.add_shape(
            type="line",
            x0=observed,
            x1=observed,
            y0=1.06 * top,
            y1=1.12 * top,
            line={"color": p.ink, "width": 1.5},
            row=1,
            col=1,
        )
        fig.add_annotation(
            x=observed,
            y=1.12 * top,
            yshift=8,
            text=str(comp),
            showarrow=False,
            font={"size": 11, "color": p.ink},
            row=1,
            col=1,
        )
    residual = np.where(region.good, (region.data - stats.fit) / np.where(region.good, region.rms, 1), np.nan)
    fig.add_scatter(
        x=wave,
        y=residual,
        name="residual",
        showlegend=False,
        line={"color": p.data, "width": 1, "shape": "hvh"},
        hovertemplate="%{y:.2f} sigma",
        row=2,
        col=1,
    )
    for level in (-1, 1):
        fig.add_hline(y=level, line={"color": p.total, "width": 1, "dash": "dot"}, row=2, col=1)
    fig.add_vrect(x0=spec.low, x1=spec.high, fillcolor=p.total, opacity=0.06, line_width=0, row=1, col=1)
    fig.update_yaxes(title_text="Flux", row=1, col=1)
    fig.update_yaxes(title_text="Residual (σ)", row=2, col=1)
    fig.update_xaxes(title_text="Vacuum wavelength (Å)", row=2, col=1)
    fig.update_layout(
        title={"text": f"{spec.filename}  {spec.low:.2f}–{spec.high:.2f} Å", "font": {"size": 14}, "x": 0.01}
    )
    return _style(fig, 480, p)


def spectrum_figure(
    spec: Spectrum,
    regions: Sequence[tuple[float, float]] = (),
    marks: Sequence[tuple[float, str]] = (),
    limits: tuple[float, float] | None = None,
    theme: str | None = None,
) -> go.Figure:
    """A whole spectrum with its error, continuum, chosen regions and line marks."""
    p = palette(theme)
    good = spec.good
    fig = go.Figure()
    # SVG works in every browser; only very long spectra need WebGL
    trace = go.Scattergl if len(spec.wave) > SVG_LIMIT else go.Scatter
    fig.add_trace(
        trace(
            mode="lines",
            x=spec.wave,
            y=np.where(good, spec.flux, np.nan),
            name="data",
            line={"color": p.data, "width": 1},
            hovertemplate="%{y:.4g}",
        )
    )
    fig.add_trace(
        trace(
            mode="lines",
            x=spec.wave,
            y=np.where(good, spec.err, np.nan),
            name="error",
            line={"color": p.error, "width": 1},
            hovertemplate="%{y:.3g}",
        )
    )
    fig.add_trace(
        trace(
            mode="lines",
            x=spec.wave,
            y=spec.cont,
            name="continuum",
            line={"color": p.total, "width": 1.5},
            hoverinfo="skip",
        )
    )
    for low, high in regions:
        fig.add_vrect(x0=low, x1=high, fillcolor=p.total, opacity=0.12, line_width=0)
    for wave, text in marks:
        fig.add_annotation(
            x=wave,
            y=1.0,
            yref="paper",
            text=text,
            showarrow=False,
            textangle=-90,
            yanchor="top",
            font={"size": 10, "color": p.ink},
        )
        fig.add_vline(x=wave, line={"color": p.parts, "width": 1, "dash": "dot"})
    fig.update_xaxes(title_text="Vacuum wavelength (Å)", range=limits)
    fig.update_yaxes(title_text="Flux")
    return _style(fig, 430, p)


def velocity_figure(
    spec: Spectrum,
    lines: Sequence[Line],
    z: float,
    comps: Sequence[Component] = (),
    limits: tuple[float, float] = (-300.0, 300.0),
    table: AtomTable | None = None,
    theme: str | None = None,
) -> go.Figure:
    """Transitions stacked on a common velocity scale about redshift ``z``."""
    p = palette(theme)
    fig = make_subplots(rows=len(lines), cols=1, shared_xaxes=True, vertical_spacing=0.01)
    for row, line in enumerate(lines, 1):
        velocity = C_KMS * (spec.wave / (line.wave * (1 + z)) - 1)
        cut = (velocity >= limits[0]) & (velocity <= limits[1])
        flux = np.where(spec.good, spec.flux / np.where(spec.cont > 0, spec.cont, 1), np.nan)
        fig.add_scatter(
            x=velocity[cut],
            y=flux[cut],
            showlegend=False,
            name=ion_name(line.element, line.level),
            line={"color": p.data, "width": 1.2, "shape": "hvh"},
            hovertemplate="%{y:.3f}",
            row=row,
            col=1,
        )
        fig.add_hline(y=1, line={"color": p.total, "width": 1}, row=row, col=1)
        fig.add_vline(x=0, line={"color": p.muted, "width": 1, "dash": "dot"}, row=row, col=1)
        for c in comps:
            if c.ion == (line.element, line.level):
                fig.add_shape(
                    type="line",
                    x0=C_KMS * ((1 + c.z) / (1 + z) - 1),
                    x1=C_KMS * ((1 + c.z) / (1 + z) - 1),
                    y0=1.1,
                    y1=1.25,
                    line={"color": p.parts, "width": 2},
                    row=row,
                    col=1,
                )
        fig.update_yaxes(
            range=[-0.1, 1.35],
            title_text=f"{ion_name(line.element, line.level)}<br>{line.wave:.1f}",
            title_font={"size": 11},
            row=row,
            col=1,
        )
    fig.update_xaxes(title_text="Velocity (km/s)", range=list(limits), row=len(lines), col=1)
    fig.update_layout(title={"text": f"z = {z:.6f}", "font": {"size": 14}})
    return _style(fig, 140 + 95 * len(lines), p)


def _component_table(fit: Fit) -> str:
    head = "".join(f"<th>{h}</th>" for h in ("#", "Ion", "z", "±", "b (km/s)", "±", "log N" if fit.log_n else "N", "±"))
    rows = []
    for i, c in enumerate(fit.result.components, 1):
        column = (f"{c.N:.4f}{c.tN}", f"{c.eN:.4f}") if fit.log_n else (f"{c.N:.4E}{c.tN}", f"{c.eN:.2E}")
        cells = (
            str(i),
            html.escape(ion_name(*c.ion)),
            f"{c.z:.8f}{c.tz}",
            f"{c.ez:.8f}",
            f"{c.b:.3f}{c.tb}",
            f"{c.eb:.3f}",
            *column,
        )
        rows.append("<tr>" + "".join(f"<td>{x}</td>" for x in cells) + "</tr>")
    return f"<table><thead><tr>{head}</tr></thead><tbody>{''.join(rows)}</tbody></table>"


def fit_table(fit: Fit) -> str:
    """HTML with the statistics and the fitted parameters."""
    r = fit.result
    return (
        f"<p>χ²/ν = {r.reduced:.5f} for {r.dof} degrees of freedom "
        f"(probability {r.prob:.3f}); AICc {r.aicc:.2f}; {r.iterations} iterations.</p>{_component_table(fit)}"
    )


def _variables(name: str) -> str:
    p = THEMES[name]
    return f"color-scheme: {name}; --paper: {p.paper}; --ink: {p.ink}; --rule: {p.error}; --shade: {p.grid}"


_PAGE = """<!DOCTYPE html>
<html lang="en" data-start="{start}"{fixed}><head><meta charset="utf-8"><title>{title}</title>
<meta name="viewport" content="width=device-width, initial-scale=1"><style>
:root {{ {light} }}
@media (prefers-color-scheme: dark) {{ :root:not([data-theme="light"]) {{ {dark} }} }}
:root[data-theme="dark"] {{ {dark} }}
body {{ font: 15px/1.5 system-ui, sans-serif; color: var(--ink); background: var(--paper);
       {layout} }}
table {{ border-collapse: collapse; font-variant-numeric: tabular-nums; margin: 1rem 0;
         display: block; overflow-x: auto }}
th, td {{ padding: .3rem .8rem; text-align: right; border-bottom: 1px solid var(--rule) }}
pre {{ border: 1px solid var(--shade); padding: 1rem; overflow-x: auto; font-size: 13px }}
#theme {{ float: right; border: 0; margin: 0; padding: 0; font-size: 13px }}
#theme label {{ margin-left: .7rem }}
</style></head><body><fieldset id="theme" aria-label="Theme">Theme
<label><input type="radio" name="theme" value="auto"> System</label>
<label><input type="radio" name="theme" value="light"> Light</label>
<label><input type="radio" name="theme" value="dark"> Dark</label></fieldset>
{body}<script>{script}</script></body></html>
"""


def _page(title: str, body: str, start: str, layout: str) -> str:
    """A page with theme buttons. ``start`` is ``system``, ``light`` or ``dark``."""
    return _PAGE.format(
        title=html.escape(title),
        body=body,
        start=start,
        fixed="" if start == "system" else f' data-theme="{start}"',
        layout=layout,
        light=_variables("light"),
        dark=_variables("dark"),
        script=theme_script(),
    )


def figure_page(figure: go.Figure, title: str, theme: str | None = None) -> str:
    """One page with a single figure, which must be drawn in :func:`drawn_theme` of the same ``theme``."""
    body = f'<div style="clear: both">{figure.to_html(full_html=False, div_id="plot")}</div>'
    return _page(title, body, page_theme(theme), "margin: 0; padding: .6rem")


def drawn_theme(theme: str | None = None) -> str:
    """Theme in which the figures of a page are drawn, before the browser adapts them."""
    start = page_theme(theme)
    return "light" if start == "system" else start


def html_report(
    fits: Sequence[Fit],
    path: str | Path,
    title: str = "pyvpfit results",
    offline: bool = True,
    theme: str | None = None,
) -> Path:
    """Write one self-contained page with statistics, parameters and zoomable plots.

    ``offline=False`` loads the plotting library from the network, for a much smaller file.
    The page has buttons for the light and dark themes. ``theme`` is the one at the start: ``system``, ``light`` or
    ``dark``; by default ``$PYVPFIT_THEME``, or else that of the reader's system.
    """
    start, drawn = page_theme(theme), drawn_theme(theme)
    parts = [f"<h1>{html.escape(title)}</h1>"]
    script: bool | str = True if offline else "cdn"
    for number, fit in enumerate(fits, 1):
        parts.append(f"<h2>Fit {number}</h2>")
        parts.append(fit_table(fit))
        for i in range(len(fit.fitset.regions)):
            figure = region_figure(fit, i, theme=drawn)
            parts.append(figure.to_html(full_html=False, include_plotlyjs=script, div_id=f"plot{len(parts)}"))
            script = False
        parts.append(f"<details><summary>fort.26 summary</summary><pre>{html.escape(fit.summary())}</pre></details>")
    path = Path(path)
    page = _page(title, "".join(parts), start, "max-width: 1100px; margin: 2rem auto; padding: 0 1rem")
    path.write_text(page, encoding="utf-8")
    return path
