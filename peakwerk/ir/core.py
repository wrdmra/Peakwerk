"""IR: zusätzliche Dateiformate (Thermo/Galactic SPC, Bruker OPUS) und Erkennung für Drag & Drop.

Die Auswertung (vendor/ir.py) liest nur Text. Binärdateien werden hier in die Textform der CSV-Leser übersetzt
(``as_text``) und über ``install`` in ``irlib.load`` eingehängt; die Ansicht bleibt unverändert."""

from __future__ import annotations

import re
from pathlib import Path

import numpy as np

from .. import spc
from . import irlib, opus

JCAMP_EXT = (".jdx", ".dx", ".jcamp")


def jcamp_type(path: Path) -> str:
    """Wert von ``##DATA TYPE=`` (groß) aus den ersten KB; '' ohne JCAMP-Kopf oder bei Fehler."""
    try:
        with open(path, "rb") as fh:
            head = fh.read(4096).decode("latin-1")
    except OSError:
        return ""
    if not head.lstrip().startswith("##"):
        return ""
    m = re.search(r"##\s*DATA[ _-]?TYPE\s*=\s*([^\r\n]*)", head, re.I)
    return m.group(1).strip().upper() if m else ""


def read_jcamp(path: Path) -> tuple[np.ndarray, np.ndarray, bool, str]:
    """x, y (aufsteigend), Transmission?, XUNITS (groß) mit dem JCAMP-Leser des IR-Teils. x bleibt in cm⁻¹, wenn der
    Kopf Mikrometer oder Nanometer meldet, sonst wie in der Datei (der IR-Leser rechnet µm/nm in cm⁻¹ um)."""
    try:
        txt = Path(path).read_text(encoding="utf-8", errors="replace")
        xs, ys, trans = irlib._jcamp(txt)
        xu = irlib._header(irlib._block(txt)).get("XUNITS", "").upper()
    except SystemExit as e:  # der Leser beendet sich bei unlesbaren Daten
        raise ValueError(f"JCAMP nicht lesbar: {e}") from e
    except (ValueError, KeyError, IndexError) as e:
        raise ValueError(f"JCAMP nicht lesbar: {e}") from e
    x, y = np.asarray(xs, float), np.asarray(ys, float)
    if len(x) < 2:
        raise ValueError("JCAMP enthält keine Datenpunkte.")
    o = np.argsort(x)
    return x[o], y[o], bool(trans), xu


def is_opus(path: Path) -> bool:
    try:
        with open(path, "rb") as fh:
            return fh.read(4) == opus.MAGIC
    except OSError:
        return False


def sniff(path: Path) -> bool:
    """True für Bruker OPUS (Magic ``0A 0A FE FE``, Endung .0/.1/…/.0000), Thermo/Galactic SPC mit IR-Typ (.spc) und
    JCAMP-DX mit ``##DATA TYPE=INFRARED …`` (.jdx/.dx/.jcamp). Liest nur den Anfang, wirft nie, CSV/TXT → False."""
    try:
        path = Path(path)
        ext = path.suffix.lower()
        if re.fullmatch(r"\.\d+", ext):
            return is_opus(path)
        if ext == ".spc":
            return spc.method(path) == "ir"
        if ext in JCAMP_EXT:
            return "INFRARED" in jcamp_type(path)
    except Exception:  # noqa: BLE001 - sniff darf nie werfen
        pass
    return False


EDGE_HINT = "Randpunkte mit exakt 0 (Geräteartefakt) verworfen"


def drop_edge_zeros(txt: str) -> str | None:
    """Manche Geräte schreiben als ersten oder letzten Punkt exakt 0 (z. B. 0 %T), was Skala, Basislinie und
    Bandenliste verfälscht. Verworfen wird ein Randpunkt mit y == 0, dessen Nachbar mehr als 20 % der gesamten
    Spanne davon entfernt liegt. Liefert den bereinigten Text, ``None``, wenn nichts zu tun ist (auch JCAMP)."""
    if "##" in txt[:500]:
        return None
    lines = txt.splitlines()
    data: list[tuple[int, float]] = []
    for i, ln in enumerate(lines):
        ln = ln.strip()
        if ";" in ln or "\t" in ln:
            ln = ln.replace(",", ".")
        p = [v for v in re.split(r"[;\t ]+|,(?=\s*[-\d.])", ln) if v]  # wie ir.py
        try:
            float(p[0])
            data.append((i, float(p[1])))
        except (ValueError, IndexError):
            continue
    if len(data) < 3:
        return None
    ys = [y for _, y in data]
    jump = 0.2 * (max(ys) - min(ys))
    bad = set()
    for side in (data, data[::-1]):
        for (i, y), (_, nxt) in zip(side, side[1:]):
            if y != 0:
                break
            if abs(nxt) > jump:
                bad.add(i)
                break
    return "\n".join(ln for i, ln in enumerate(lines) if i not in bad) + "\n" if bad else None


def _cleaned(path: str | Path) -> str | None:
    if Path(path).suffix.lower() not in (".csv", ".txt", ".dpt", ".asc", ".dat"):
        return None
    return drop_edge_zeros(Path(path).read_text(encoding="utf-8", errors="replace"))


def hint(path: Path) -> str:
    """Hinweis zur Datei (z. B. mehrere Unterspektren), sonst ''."""
    try:
        if Path(path).suffix.lower() == ".spc":
            return spc.read(path).hint
        return EDGE_HINT if _cleaned(path) is not None else ""
    except (OSError, ValueError):
        return ""


def as_text(path: str | Path) -> str | None:
    """Text im Format der CSV-Leser für SPC/OPUS-Dateien und für Textdateien mit Nullpunkten am Rand
    (``drop_edge_zeros``), ``None`` für alles andere (normaler Textleser)."""
    p = Path(path)
    if is_opus(p):
        x, y = opus.read(p)
        head = "ABSORBANCE"
    elif p.suffix.lower() == ".spc":
        s = spc.read(p)
        x, y = spc.to_cm1(s), s.y
        head = {spc.ABSORBANCE: "ABSORBANCE", spc.TRANSMITTANCE: "TRANSMITTANCE"}.get(s.fytype, "")
    else:
        return _cleaned(p)
    return head + "\n" + "\n".join(f"{a:.6f} {b:.8g}" for a, b in zip(x, y)) + "\n"


def install() -> None:
    """``irlib.load`` liest zusätzlich SPC und OPUS (``analyze``, ``compare`` und ``search`` rufen es auf)."""
    plain = irlib.load

    def load(path, ytype="auto", baseline=False, atr=False):
        txt = as_text(path)
        return irlib.parse(txt, ytype, baseline, atr) if txt is not None else plain(path, ytype, baseline, atr)

    irlib.load = load
