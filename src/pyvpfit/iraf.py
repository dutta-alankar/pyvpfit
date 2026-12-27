"""Old IRAF images: a ``.imh`` header with its ``.pix`` pixel file (versions 1 and 2)."""

from __future__ import annotations

import struct
from pathlib import Path

import numpy as np
from astropy.io import fits

_TYPES = {3: "i2", 4: "i4", 5: "i4", 6: "f4", 7: "f8", 11: "u2"}
#: Byte offsets of pixel type, dimensions, axis lengths, physical lengths, pixel offset,
#: pixel file name (and its length), and the end of the fixed part, for versions 1 and 2
_LAYOUT = {1: (16, 20, 24, 52, 88, 412, 160, 2052), 2: (10, 18, 22, 50, 86, 126, 255, 2046)}


def _pixel_file(path: Path, name: str) -> Path:
    """``HDR$x.pix`` is relative to the header; other names may carry a ``host!`` prefix."""
    name = name.split("!")[-1]
    relative = name.removeprefix("HDR$")
    for candidate in (path.parent / relative, path.parent / Path(name).name, path.with_suffix(".pix")):
        if candidate.is_file():
            return candidate
    raise FileNotFoundError(f"{path}: pixel file {name!r} not found")


def _cards(text: str) -> fits.Header:
    header = fits.Header()
    for line in text.split("\n"):
        if line[:8].strip() and line.strip("\0 "):
            try:
                header.append(fits.Card.fromstring(line[:80].ljust(80)))
            except (ValueError, fits.VerifyError):
                continue
    return header


def read_imh(path: str | Path) -> tuple[np.ndarray, fits.Header]:
    """Pixels and header cards of an IRAF image."""
    path = Path(path)
    raw = path.read_bytes()
    if raw[:5] == b"imhv2":
        version, order = 2, ">"
    elif raw[:10] in (b"i\0m\0h\0d\0r\0", b"\0i\0m\0h\0d\0r"):
        version, order = 1, "<" if raw[0] else ">"
    else:
        raise ValueError(f"{path} is not an IRAF image header")
    o_type, o_ndim, o_len, o_phys, o_pix, o_name, name_length, o_user = _LAYOUT[version]

    def integers(offset: int, count: int = 1) -> tuple[int, ...]:
        return struct.unpack_from(f"{order}{count}i", raw, offset)

    def text(part: bytes) -> str:
        if version == 1:
            part = part[0 if order == "<" else 1 :: 2]
        return part.decode("latin-1")

    ndim = integers(o_ndim)[0]
    if not 1 <= ndim <= 7:
        raise ValueError(f"{path}: {ndim} dimensions")
    shape, physical = integers(o_len, ndim)[::-1], integers(o_phys, ndim)[::-1]
    kind = integers(o_type)[0]
    if kind not in _TYPES:
        raise ValueError(f"{path}: pixel type {kind} is not supported")
    swapped = order if version == 1 else "<" if struct.unpack_from(">i", raw, 14)[0] == 1 else ">"
    name = text(raw[o_name : o_name + name_length]).split("\0")[0]
    start = (integers(o_pix)[0] - 1) * 2
    data = np.fromfile(
        _pixel_file(path, name), np.dtype(swapped + _TYPES[kind]), int(np.prod(physical)), offset=start
    ).reshape(physical)
    return data[tuple(slice(n) for n in shape)].astype(float), _cards(text(raw[o_user:]))


def write_imh(path: str | Path, data: np.ndarray, header: fits.Header | None = None, version: int = 2) -> Path:
    """Write single-precision pixels as an IRAF image (little-endian version 1, or version 2)."""
    path = Path(path).with_suffix(".imh")
    data = np.atleast_1d(np.asarray(data, float))
    o_type, o_ndim, o_len, o_phys, o_pix, o_name, _, o_user = _LAYOUT[version]
    order = "<" if version == 1 else ">"
    raw = bytearray(o_user)

    def text(value: str) -> bytes:
        return value.encode("latin-1") if version == 2 else value.encode("utf-16-le")

    def put(offset: int, *values: int) -> None:
        struct.pack_into(f"{order}{len(values)}i", raw, offset, *values)

    magic = text("imhv2" if version == 2 else "imhdr")
    raw[: len(magic)] = magic
    lengths = data.shape[::-1]
    put(o_type, 6)
    put(o_ndim, data.ndim)
    put(o_len, *lengths)
    put(o_phys, *lengths)
    put(o_pix, 513)
    if version == 2:
        put(14, 0)
    name = text("HDR$" + path.with_suffix(".pix").name)
    raw[o_name : o_name + len(name)] = name
    cards = "".join(str(card)[:80].ljust(80) + "\n" for card in (header or fits.Header()).cards) + "\0"
    put(12 if version == 1 else 6, (o_user + len(text(cards))) // 4 + 1)
    path.write_bytes(bytes(raw) + text(cards) + bytes(8))
    path.with_suffix(".pix").write_bytes(text("impix" if version == 1 else "impv2").ljust(1024, b"\0")
                                         + data.astype(order + "f4").tobytes())  # fmt: skip
    return path
