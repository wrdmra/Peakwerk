"""Thermo/Galactic SPC lesen (struct + numpy), nach der öffentlichen Formatbeschreibung „A Brief Guide to SPC File
Format“ (neues Format, Byte 1 = 0x4B LSB bzw. 0x4C MSB). Liefert das erste Unterspektrum und sagt, zu welcher
Methode (IR, UV/Vis, Raman) die Datei gehört."""

from __future__ import annotations

import struct
from dataclasses import dataclass
from pathlib import Path

import numpy as np

HEADER = 512
# fxtype (x-Einheit) nach Spezifikation: 1 Wellenzahl cm⁻¹, 2 µm, 3 nm, 13 Raman-Verschiebung cm⁻¹
WAVENUMBER, MICROMETER, NANOMETER, RAMAN_SHIFT = 1, 2, 3, 13
# fexper (Experimenttyp): 4 FT-IR/FT-NIR/FT-Raman, 6 UV/Vis, 10 Raman (5 = NIR wird bewusst keiner Methode zugeordnet)
FT_IR, UV_VIS, RAMAN = 4, 6, 10
# fytype: 2 Absorbanz, 128 Transmission
ABSORBANCE, TRANSMITTANCE = 2, 128


@dataclass
class Spc:
    x: np.ndarray
    y: np.ndarray
    fxtype: int
    fytype: int
    fexper: int
    nsub: int  # Zahl der Unterspektren in der Datei
    z: float = 0.0  # z-Wert (subtime) des Unterspektrums

    @property
    def hint(self) -> str:
        return f"Die Datei enthält {self.nsub} Unterspektren, gezeigt wird das erste." if self.nsub > 1 else ""


def _fields(b: bytes) -> tuple:
    """(Byte-Ordnung, Flags, Version, fexper, fexp, fnpts, ffirst, flast, fnsub, fxtype, fytype) aus dem Kopf."""
    if len(b) < HEADER:
        raise ValueError("Keine SPC-Datei (zu kurz).")
    ver = b[1]
    if ver == 0x4D:
        raise ValueError("Altes SPC-Format (Version 0x4D) wird nicht unterstützt; bitte als neues Format speichern.")
    if ver not in (0x4B, 0x4C):
        raise ValueError("Keine SPC-Datei (Versionsbyte 0x4B/0x4C fehlt).")
    o = "<" if ver == 0x4B else ">"
    flags, _, exper, fexp = b[0], b[1], b[2], struct.unpack("b", b[3:4])[0]
    npts, first, last, nsub = struct.unpack(o + "Idd", b[4:24]) + struct.unpack(o + "I", b[24:28])
    return o, flags, ver, exper, fexp, npts, first, last, nsub, b[28], b[29]


def _plausible(f: tuple) -> bool:
    _, flags, _, exper, _, npts, first, last, nsub, xt, _ = f
    return (exper <= 20 and (xt <= 30 or xt == 255) and np.isfinite(first) and np.isfinite(last)
            and 0 < nsub < 100_000 and (npts < 10_000_000))


def method(path: Path) -> str | None:
    """'ir', 'uv', 'raman' oder None (andere/allgemeine Typen, kein neues SPC, nicht lesbar)."""
    try:
        with open(path, "rb") as fh:
            f = _fields(fh.read(HEADER))
    except (OSError, ValueError, struct.error):
        return None
    if not _plausible(f):
        return None
    exper, xt = f[3], f[9]
    # shortcut: fexper = 0 (allgemein) ist bei Gerätedateien häufig; dann entscheidet die x-Einheit. Wellenzahl
    # allgemein gilt als IR, nm allgemein bleibt unbestimmt (UV oder NIR). Nachrüsten bei Dateien, die falsch landen.
    if xt == RAMAN_SHIFT and exper in (0, FT_IR, RAMAN) or exper == RAMAN and xt == WAVENUMBER:
        return "raman"
    if exper == UV_VIS and xt in (WAVENUMBER, MICROMETER, NANOMETER):
        return "uv"
    if exper in (0, FT_IR) and xt == WAVENUMBER or exper == FT_IR and xt == MICROMETER:
        return "ir"
    return None


def _arr(b: bytes, dt: str, n: int, pos: int) -> np.ndarray:
    if pos + n * np.dtype(dt).itemsize > len(b):
        raise ValueError("SPC-Datei abgeschnitten (weniger Daten als im Kopf angegeben).")
    return np.frombuffer(b, dt, n, pos).astype(float)


def read(path: Path, index: int = 0) -> Spc:
    """Unterspektrum ``index`` (ab 0). ValueError mit deutscher Meldung bei kaputten oder nicht unterstützten Dateien."""
    b = Path(path).read_bytes()
    f = _fields(b)
    o, flags, _, exper, fexp, npts, first, last, nsub, xt, yt = f
    if not _plausible(f):
        raise ValueError("Die SPC-Kopfdaten sind unplausibel (keine gültige SPC-Datei).")
    txyxys, txvals, tsprec = bool(flags & 0x40), bool(flags & 0x80), bool(flags & 0x01)
    pos, x = HEADER, None
    if txvals and not txyxys:
        x = _arr(b, o + "f4", npts, pos)
        pos += 4 * npts
    for i in range(index + 1):
        if pos + 32 > len(b):
            raise ValueError("SPC-Datei abgeschnitten (Unterdateikopf fehlt).")
        # Unterdateikopf: subflgs, subexp, subindx, subtime, subnext, subnois, subnpts, subscan
        sub = struct.unpack(o + "BbHfffII", b[pos:pos + 24])
        pos += 32
        n = sub[6] if txyxys else npts
        if not 0 < n < 10_000_000:
            raise ValueError("Die SPC-Datei enthält keine Punkte.")
        if i < index:  # überspringen: (x je Unterdatei) und y
            wide = fexp == -128 or sub[1] == -128 or not tsprec
            pos += (4 * n if txyxys else 0) + n * (4 if wide else 2)
    if txyxys:
        x = _arr(b, o + "f4", n, pos)
        pos += 4 * n
    exp = fexp if sub[1] == 0 else sub[1]
    if exp == -128 or fexp == -128:  # 0x80: y als 32-Bit-Float
        y = _arr(b, o + "f4", n, pos)
    else:
        y = _arr(b, o + ("i2" if tsprec else "i4"), n, pos) * 2.0 ** (exp - (16 if tsprec else 32))
    if x is None:  # gleichmäßige Achse
        x = np.linspace(first, last, n)
    return Spc(x, y, xt, yt, exper, nsub, float(sub[3]))


def to_cm1(s: Spc) -> np.ndarray:
    return _axis(s, {WAVENUMBER: 1.0, RAMAN_SHIFT: 1.0}, {MICROMETER: 1e4, NANOMETER: 1e7})


def to_nm(s: Spc) -> np.ndarray:
    return _axis(s, {NANOMETER: 1.0}, {WAVENUMBER: 1e7}, {MICROMETER: 1e3})


def _axis(s: Spc, same: dict, inverse: dict, scale: dict | None = None) -> np.ndarray:
    x = s.x
    if s.fxtype in same:
        return x
    if s.fxtype in (scale or {}):
        return x * scale[s.fxtype]
    if s.fxtype in inverse:
        if np.any(x <= 0):
            raise ValueError("Die x-Achse enthält Werte ≤ 0 und lässt sich nicht umrechnen.")
        return inverse[s.fxtype] / x
    raise ValueError(f"SPC-Achseneinheit {s.fxtype} (fxtype) wird nicht unterstützt.")
