"""Colours of the light and dark themes, shared by every kind of plot."""

from __future__ import annotations

import json
import os
from dataclasses import asdict, dataclass
from pathlib import Path

#: Environment variable with the theme used when none is given
VARIABLE = "PYVPFIT_THEME"


@dataclass(frozen=True)
class Palette:
    """Colours of one theme."""

    paper: str
    ink: str
    muted: str
    grid: str
    data: str
    error: str
    total: str
    parts: str
    #: PGPLOT colour indices 0 to 15; 0 is the background and 1 the foreground
    indices: tuple[str, ...]


THEMES = {
    "light": Palette(
        paper="#ffffff",
        ink="#191919",
        muted="#666666",
        grid="#efefef",
        data="#666666",
        error="#b9b9b9",
        total="#257de0",
        parts="#f47230",
        indices=(
            *("white", "black", "red", "limegreen", "blue", "turquoise", "magenta", "gold", "darkorange"),
            *("yellowgreen", "mediumspringgreen", "dodgerblue", "purple", "deeppink", "dimgrey", "lightgrey"),
        ),
    ),
    "dark": Palette(
        paper="#191919",
        ink="#efefef",
        muted="#9c9c9c",
        grid="#2e2e2e",
        data="#9c9c9c",
        error="#5c5c5c",
        total="#338ced",
        parts="#e76624",
        indices=(
            *("#191919", "#efefef", "tomato", "limegreen", "cornflowerblue", "turquoise", "magenta", "gold"),
            *("darkorange", "yellowgreen", "mediumspringgreen", "dodgerblue", "mediumorchid", "deeppink"),
            *("#9c9c9c", "#5c5c5c"),
        ),
    ),
}


def theme_name(name: str | None = None) -> str:
    """``light`` or ``dark``: the given name, else ``$PYVPFIT_THEME``, else light."""
    chosen = (name or os.environ.get(VARIABLE) or "light").strip().lower()
    if chosen not in THEMES:
        raise ValueError(f"unknown theme {chosen!r}: choose light or dark")
    return chosen


def palette(name: str | None = None) -> Palette:
    """The colours of a theme, chosen as in :func:`theme_name`."""
    return THEMES[theme_name(name)]


def page_theme(name: str | None = None) -> str:
    """Start theme of a page that can switch: as :func:`theme_name`, but ``system`` when nothing is chosen."""
    chosen = (name or os.environ.get(VARIABLE) or "system").strip().lower()
    return chosen if chosen == "system" else theme_name(chosen)


def theme_script() -> str:
    """Browser code that shows the plots of a page in its theme."""
    colours = {name: {k: v for k, v in asdict(p).items() if k != "indices"} for name, p in THEMES.items()}
    text = (Path(__file__).parent / "data" / "theme.js").read_text(encoding="utf-8")
    return text.replace("const themes = THEMES", f"const themes = {json.dumps(colours)}")
