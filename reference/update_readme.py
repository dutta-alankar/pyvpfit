"""Put the latest comparison into README.md, between its two marker comments."""

import sys
from pathlib import Path

START, END = "<!-- comparison:start -->", "<!-- comparison:end -->"


def update(readme: Path, comparison: Path) -> None:
    text = readme.read_text()
    head, rest = text.split(START)
    _, tail = rest.split(END)
    readme.write_text(f"{head}{START}\n{comparison.read_text().strip()}\n{END}{tail}")


if __name__ == "__main__":
    update(Path(sys.argv[1]), Path(sys.argv[2]))
