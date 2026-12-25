"""IR: zusätzliche Dateiformate (Thermo/Galactic SPC, Bruker OPUS) und Erkennung für Drag & Drop.

Die Auswertung (vendor/ir.py) liest nur Text. Binärdateien werden hier in die Textform der CSV-Leser übersetzt
(``as_text``) und über ``install`` in ``irlib.load`` eingehängt; die Ansicht bleibt unverändert."""

from __future__ import annotations

import re
from pathlib import Path

import numpy as np

from .. import spc
from . import irlib, opus
from .. import tabelle

JCAMP_EXT = (".jdx", ".dx", ".jcamp")


X_UNITS = {"cm-1": "Wellenzahl / cm⁻¹", "um": "λ / µm"}


def x_from_cm(cm, unit: str):
    """Wellenzahl (cm⁻¹) → cm⁻¹ oder µm (= 10⁴/ν̃). Die Abbildung ist ihre eigene Umkehrung."""
    cm = np.asarray(cm, float)
    return 1e4 / cm if unit == "um" else cm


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
    JCAMP-DX mit ``##DATA TYPE=INFRARED …`` (.jdx/.dx/.jcamp), dazu CSV/TXT, die eindeutig ein Transmissionsspektrum
    sind (``_transmission``). Wirft nie."""
    try:
        path = Path(path)
        ext = path.suffix.lower()
        if re.fullmatch(r"\.\d+", ext):
            return is_opus(path)
        if ext == ".spc":
            return spc.method(path) == "ir"
        if ext in JCAMP_EXT:
            return "INFRARED" in jcamp_type(path)
        if ext in (".csv", ".txt", ".dpt", ".asc", ".dat"):
            return _transmission(path)
    except Exception:  # noqa: BLE001 - sniff darf nie werfen
        pass
    return False


def _transmission(path: Path) -> bool:
    """Zwei Spalten über den ganzen mittleren IR-Bereich mit gleichmäßiger Schrittweite, die meisten Werte nahe dem
    Höchstwert (Banden zeigen nach unten).
    shortcut: Extinktionsspektren ohne Kopf sehen aus wie Raman; sie öffnen weiter im gewählten Reiter."""
    if path.stat().st_size > 5_000_000:
        return False
    from ..ms.core import _cells

    text = path.read_text(encoding="utf-8-sig", errors="replace")
    b = tabelle.block(text)
    rows = []
    for line in text.splitlines() if b is None else b.head:
        cells = [c for c in _cells(line) if c.strip()]
        try:
            rows.append([float(c) for c in cells] if len(cells) == 2 else [])
        except ValueError:
            rows.append([])
        if len(rows) == 60 and not any(rows):  # langer Textkopf: anderes Format
            return False
    a = np.array([r for r in rows if r], dtype=float).reshape(-1, 2)
    total = len(rows)
    if b is not None:
        total += b.lines
        if b.a.shape[1] == 2:
            a = np.concatenate([a, b.a])
    if len(a) < 500 or len(a) < 0.9 * total or not np.isfinite(a).all():
        return False
    x, y = a.T
    step = np.abs(np.diff(x))
    return bool(300 <= x.min() <= 800 and 3500 <= x.max() <= 8000 and np.ptp(step) < 0.05 * np.median(step)
                and -5 <= y.min() and y.max() <= 150 and np.median(y) > 0.5 * y.max())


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
    if rez := tabelle.lookup(p):
        return tabelle.normalized(tabelle.lines(p), rez)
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


class Arrays:
    """Schon geladene Absorbanz (z. B. mit der Grundlinie des Programms), die ``irlib.analyze`` wie eine Datei liest."""

    def __init__(self, xs, ys, metadata: dict):
        self.xs, self.ys, self.metadata = list(xs), list(ys), metadata


def fragment_entries(result: dict) -> list[dict]:
    """Gruppen eines Analyse-Ergebnisses für die gemeinsame Fragmentliste, ohne Schwelle (die setzt der Aufrufer).
    ``precision``/``recall``: Testwerte des Modells ohne Summenformel, ``None``, wenn unbekannt."""
    return [{"group": g["group"], "p": g["p"], "bands": [e["cm-1"] for e in g.get("evidence", [])],
             "precision": g.get("test_precision"), "recall": g.get("test_recall"),
             **({"status": g["status"]} if "status" in g else {})} for g in result.get("groups", [])]


def install() -> None:
    """``irlib.load`` liest zusätzlich SPC, OPUS und ``Arrays`` (``analyze``, ``compare``, ``search`` rufen es auf)."""
    plain = irlib.load

    def load(path, ytype="auto", baseline=False, atr=False):
        if isinstance(path, Arrays):
            return (*irlib._prep(path.xs, path.ys, False, baseline, atr), path.metadata)
        txt = as_text(path)
        return irlib.parse(txt, ytype, baseline, atr) if txt is not None else plain(path, ytype, baseline, atr)

    irlib.load = load
