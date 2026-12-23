"""Karte aus einer Reihe (Zeit, Temperatur, Konzentration, Anregungswellenlänge) ohne GUI: Spektren lesen, gemeinsames
Raster, Schnitte, Streulicht der Anregungs-Emissions-Karte, Singulärwerte und CSV-Matrix."""

from __future__ import annotations

import csv
import io
import re
from pathlib import Path

import numpy as np

from . import fileio, spc, tabelle, trend, vergleich, verrechnen
from .ir import core as ircore, irlib, opus
from .raman import core as raman
from .uv import core as uv

METHODS = ("uv", "pl", "ir", "raman", "xrd")
# Art der zweiten Achse → Einheiten; „ex“ ist die Anregungswellenlänge (Anregungs-Emissions-Karte)
KINDS = {"time": "Zeit", "temp": "Temperatur", "conc": "Konzentration", "ex": "Anregungswellenlänge", "free": "Größe"}
GRID_MAX = 4000  # shortcut: höchstens so viele Rasterpunkte, feiner, wenn jemand schmalere Banden vergleicht
SPECTRUM_MAX = 1000  # shortcut: Unterspektren je SPC-Datei, mehr, wenn eine längere Reihe vorkommt


def units(kind: str) -> list[str]:
    return ["nm"] if kind == "ex" else trend.units(kind) if kind != "free" else [""]


def axis_label(kind: str, unit: str) -> str:
    from .i18n import tr

    if kind == "ex":
        return tr("Anregungswellenlänge") + " / nm"
    return trend.axis_label({"kind": kind, "unit": unit})


# ------------------------------------------------------------------ Lesen

def _absorbance(xs, ys, trans: bool) -> tuple[np.ndarray, np.ndarray]:
    """IR als Absorbanz (x aufsteigend), nicht je Spektrum auf 0–1 normiert wie im IR-Reiter: sonst wäre der Verlauf
    einer Bande über die Reihe falsch. Transmission über 1,5 gilt als Prozent."""
    x, y = np.asarray(xs, float), np.asarray(ys, float)
    if trans:
        y = y / (100 if np.nanmax(y) > 1.5 else 1)
        y = -np.log10(np.maximum(y, 1e-4))
    o = np.argsort(x, kind="stable")
    return x[o], y[o]


def _ir(path: Path, spectrum: str) -> tuple[np.ndarray, np.ndarray]:
    try:
        with opus.selected(path, spectrum):
            text = ircore.as_text(path)
        text = Path(path).read_text(encoding="utf-8-sig", errors="replace") if text is None else text
        return _absorbance(*(irlib._jcamp(text) if "##" in text[:500] else irlib._csv(text)))
    except SystemExit as e:  # der IR-Leser beendet sich bei unlesbaren Daten
        raise ValueError(str(e)) from e


def _spc(method: str, path) -> list[tuple[str, np.ndarray, np.ndarray]]:
    first = spc.read(path)
    n = min(first.nsub, SPECTRUM_MAX)
    if n < 2:
        return []
    out = []
    for i in range(n):
        s = spc.read(path, i)
        if method == "uv":
            x, y = uv._spc_nm(s)
        elif method == "ir":
            known = {spc.ABSORBANCE: False, spc.TRANSMITTANCE: True}
            x, y = _absorbance(spc.to_cm1(s), s.y, known.get(s.fytype, irlib._is_trans(s.y)))
        else:
            x = spc.to_nm(s) if method == "pl" else spc.to_cm1(s)
            o = np.argsort(x, kind="stable")
            x, y = x[o], s.y[o]
        out.append((f"Unterspektrum {i + 1}", x, y))
    return out


def columns(method: str, path) -> list[tuple[str, np.ndarray, np.ndarray]]:
    """Messspalten bzw. Unterspektren einer Datei als (Name, x aufsteigend, y); [] bei nur einem oder wenn die Methode
    dafür schon eigene Messungen kennt (PXRD-Scans, OPUS-Blöcke: ``vergleich.spectrum_names``)."""
    path = Path(path)
    if path.suffix.lower() == ".spc" and method != "xrd":
        return _spc(method, path)
    if method == "uv":
        return uv.spectra(path)
    if path.suffix.lower() not in (".csv", ".txt", ".dat", ".asc", ".xy", ".tsv") and not tabelle.lookup(path):
        return []
    head, a, pairs = uv.table_rows(path)
    if a is None:
        return []
    spalten = tabelle.kopf(path)
    unit = tabelle.column(spalten, 0).unit.lower()
    out: list[tuple[str, np.ndarray, np.ndarray]] = []
    for name, i, j in uv.table_names(head, a.shape[1], pairs):
        m = np.isfinite(a[:, i]) & np.isfinite(a[:, j])
        if m.sum() < 2:
            continue
        x, y = a[m, i], a[m, j]
        if method == "pl":
            nm, factor = uv.nm_from_head(x, tabelle.column(spalten, i))
            if factor is not None:
                keep = np.isfinite(nm)
                x, y = nm[keep], (y / factor)[keep]
        elif method in ("ir", "raman") and unit in ("nm", "um", "å", "ev"):
            raise ValueError("Tabelle mit mehreren Spalten: x-Achse in cm⁻¹ erwartet.")
        if method == "ir":  # Größe aus dem Spaltenkopf, sonst wie bei Einzeldateien aus den Werten geschätzt
            q = tabelle.column(spalten, j).q
            x, y = _absorbance(x, y, q == "trans" if q else irlib._is_trans(y))
        o = np.argsort(x, kind="stable")
        while name in [k for k, _, _ in out]:
            name += "*"
        out.append((name, x[o], y[o]))
    return out if len(out) > 1 else []


def pick(method: str, path, spectrum: str) -> tuple[np.ndarray, np.ndarray] | None:
    """Eine Messspalte bzw. ein Unterspektrum; None, wenn die Datei keine unter dem Namen hat."""
    try:
        return next(((x, y) for n, x, y in columns(method, path) if n == spectrum), None)
    except (OSError, ValueError):
        return None


def names(method: str, path) -> list[str]:
    """Messungen der Datei zum Auswählen; [] bei nur einer."""
    found = [n for n, _, _ in columns(method, path)]
    return found or (vergleich.spectrum_names(method, path) if method in ("ir", "xrd") else [])


def load_file(method: str, path, spectra: list[str]) -> dict[str, tuple[np.ndarray, np.ndarray]]:
    """Die gewählten Messungen einer Datei; die Datei wird für Spalten und Unterspektren nur einmal gelesen."""
    found = {n: (x, y) for n, x, y in columns(method, path)} if any(spectra) else {}
    return {s: found[s] if s in found else _ir(path, s) if method == "ir" else vergleich.load(method, path, s)
            for s in spectra}


# ------------------------------------------------------------------ Vorschlag für die zweite Achse

_HEADS = {"temp": r"temp", "time": r"time|zeit", "conc": r"conc|konz", "ex": r"excit|anregung|\bex\b"}
_NUMBER = r"(\d+(?:[.,]\d+)?)"


def _value(text: str) -> float:
    return float(text.replace(",", "."))


def _from_name(name: str, kind: str, unit: str) -> float | None:
    if kind == "ex":
        m = (re.search(rf"(?i)(?<![a-z])(?:ex|exc|λex|anregung)[ _=:-]*{_NUMBER}", name)
             or re.search(rf"(?<![\d.,]){_NUMBER}[ _]?nm(?![a-z])", name))
        return _value(m[1]) if m else None
    return trend.suggest(name, kind, unit) if kind != "free" else None


def suggest(path, spectrum: str, kind: str, unit: str) -> tuple[float | None, str]:
    """(Wert, Herkunft) aus Spaltenkopf, Dateikopf, z-Wert der SPC-Datei oder Dateiname – nur ein Vorschlag, den der
    Nutzer bestätigt; (None, "") wenn nichts Eindeutiges dasteht."""
    path = Path(path)
    if spectrum and not spectrum.startswith(("Unterspektrum ", "Spalte ")):
        sign = "[-−]?" if kind in ("temp", "free") else ""
        if m := re.fullmatch(rf"\s*({sign}){_NUMBER}\s*\**", spectrum):  # Spaltenkopf ist nur eine Zahl
            return _value(m[2]) * (-1 if m[1] else 1), "Spaltenkopf"
        if (v := _from_name(spectrum, kind, unit)) is not None:
            return v, "Spaltenkopf"
    if path.suffix.lower() == ".spc" and spectrum.startswith("Unterspektrum "):
        try:
            z = spc.read(path, int(spectrum.split()[1]) - 1).z
        except (OSError, ValueError):
            z = 0.0
        return (z, "z-Wert der SPC-Datei") if z else (None, "")
    if not spectrum:  # Dateikopf gilt für die ganze Datei, nicht für eine von mehreren Spalten
        if kind == "ex":
            if v := raman.file_laser(path):
                return v, "Dateikopf"
        elif kind in _HEADS:
            try:
                head = tabelle.lines(path)[:60]
            except (OSError, ValueError):
                head = []
            found = {v for line in head if re.search(rf"(?i){_HEADS[kind]}", line)
                     and (v := trend.suggest(re.sub(r"[:=,;\t]+", " ", line), kind, unit)) is not None}
            if len(found) == 1:
                return found.pop(), "Dateikopf"
    if not spectrum and (v := _from_name(path.stem, kind, unit)) is not None:
        return v, "Dateiname"
    return None, ""


# ------------------------------------------------------------------ Matrix und Schnitte

def matrix(spectra: list[tuple[np.ndarray, np.ndarray]]) -> tuple[np.ndarray, np.ndarray]:
    """Gemeinsames Raster x und Z (Spektren × Punkte). Jedes Spektrum wird nur zwischen seinem ersten und letzten
    Messpunkt interpoliert, sonst NaN (nie extrapoliert). Gleiche Raster bleiben unverändert."""
    first = spectra[0][0]
    if all(np.array_equal(x, first) for x, _ in spectra[1:]):
        return first, np.array([y for _, y in spectra], float)
    lo, hi = min(x[0] for x, _ in spectra), max(x[-1] for x, _ in spectra)
    step = min(float(np.median(np.diff(x)[np.diff(x) > 0])) for x, _ in spectra if x[-1] > x[0])
    grid = np.linspace(lo, hi, min(GRID_MAX, int(round((hi - lo) / step)) + 1))
    z = np.full((len(spectra), len(grid)), np.nan)
    for i, (x, y) in enumerate(spectra):
        inside = (grid >= x[0]) & (grid <= x[-1])
        z[i, inside] = np.interp(grid[inside], x, y)
    return grid, z


def cells(coords: np.ndarray, n: int) -> tuple[np.ndarray, float, float]:
    """Für ``n`` gleich große Bildpunkte den Index des nächsten Wertes aus ``coords`` (aufsteigend, verschieden) und die
    Ränder: maßstäbliche Zellen bis zur Mitte zum Nachbarn, keine Interpolation."""
    mid = (coords[1:] + coords[:-1]) / 2
    lo, hi = coords[0] - (mid[0] - coords[0]), coords[-1] + (coords[-1] - mid[-1])
    centers = lo + (np.arange(n) + 0.5) * (hi - lo) / n
    return np.searchsorted(mid, centers), float(lo), float(hi)


def image(values: np.ndarray, x: np.ndarray, z: np.ndarray) -> tuple[np.ndarray, tuple[float, float, float, float]]:
    """Bild mit maßstäblichen Achsen (Zeile 0 = kleinster Wert) und Rechteck (x0, y0, Breite, Höhe). Gleiche Werte der
    zweiten Achse: nur das erste Spektrum."""
    uniq, first = np.unique(values, return_index=True)
    gap = float(np.min(np.diff(uniq)))
    # shortcut: höchstens 2000 Zeilen, sehr ungleiche Abstände (>1:1000) verlieren die schmalsten Zellen
    rows = min(2000, max(600, int(3 * (uniq[-1] - uniq[0]) / gap)))
    r, y0, y1 = cells(uniq, rows)
    ux, fx = np.unique(x, return_index=True)
    c, x0, x1 = cells(ux, min(GRID_MAX, max(2, len(ux))))
    return z[np.ix_(first[r], fx[c])], (x0, y0, x1 - x0, y1 - y0)


def cut_value(values: np.ndarray, v: float) -> int:
    """Gemessenes Spektrum, das ``v`` am nächsten liegt (waagerechter Schnitt: nie zwischen Spektren interpoliert)."""
    return int(np.argmin(np.abs(values - v)))


def cut_x(spectra: list[tuple[np.ndarray, np.ndarray]], at: float) -> np.ndarray:
    """Signal jedes Spektrums bei ``at``, aus seinen eigenen Messpunkten; NaN außerhalb."""
    return np.array([np.interp(at, x, y, left=np.nan, right=np.nan) for x, y in spectra])


# ------------------------------------------------------------------ Streulicht

def scatter_lines(ex: np.ndarray, solvent: str) -> list[tuple[str, np.ndarray, np.ndarray]]:
    """(Text, λ von, λ bis) je Anregungswellenlänge: Rayleigh 1. und 2. Ordnung (λem = λex, 2·λex) und die
    Raman-Banden des Lösungsmittels aus ``verrechnen.RAMAN`` (NaN, wo eine Bande nicht liegt)."""
    ex = np.asarray(ex, float)
    out = [("Rayleigh 1. Ordnung", ex, ex), ("Rayleigh 2. Ordnung", 2 * ex, 2 * ex)]
    for lo_cm, hi_cm, label in verrechnen.RAMAN.get(solvent, []):
        found = [{t: (lo, hi) for lo, hi, t in verrechnen.solvent_raman(e, solvent)} for e in ex]
        key = next((t for f in found for t in f if t.startswith(label)), None)
        if key is None:
            continue
        lo = np.array([f.get(key, (np.nan, np.nan))[0] for f in found])
        hi = np.array([f.get(key, (np.nan, np.nan))[1] for f in found])
        out.append((f"Raman {key}", lo, hi))
    return out


def scatter_mask(x: np.ndarray, ex: np.ndarray, solvent: str, width: float) -> np.ndarray:
    """True, wo im Raster (Emission in nm) Streulicht liegt: Linie ± ``width`` nm."""
    mask = np.zeros((len(ex), len(x)), bool)
    for _, lo, hi in scatter_lines(ex, solvent):
        mask |= (x >= (lo - width)[:, None]) & (x <= (hi + width)[:, None])
    return mask


# ------------------------------------------------------------------ Zahl der Beiträge

def contributions(z: np.ndarray) -> tuple[np.ndarray, np.ndarray, float, int]:
    """Singulärwerte, Rest (Standardabweichung) nach k = 1 … Beiträgen, geschätztes Rauschen σ und Zahl der Beiträge
    über dem Rauschen. Nur Spalten, in denen jedes Spektrum einen Wert hat. σ aus zweiten Differenzen entlang x
    (Median, robust gegen Banden); Schwelle σ·(√m + √n) ist der größte Singulärwert reinen Rauschens, plus 10 %.
    shortcut: weißes Rauschen angenommen; korreliertes (geglättetes) Rauschen nachrüsten, wenn Daten es zeigen."""
    z = z[:, np.all(np.isfinite(z), axis=0)]
    m, n = z.shape
    if m < 2 or n < 3:
        raise ValueError("Zu wenig gemeinsamer Bereich für eine Zerlegung.")
    d2 = np.diff(z, 2, axis=1)
    sigma = float(1.4826 * np.median(np.abs(d2)) / np.sqrt(6))
    s = np.linalg.svd(z, compute_uv=False)
    rest = np.sqrt(np.maximum(np.cumsum(s[::-1] ** 2)[::-1] - s ** 2, 0) / (m * n))
    k = int(np.sum(s > max(1.1 * sigma * (np.sqrt(m) + np.sqrt(n)), s[0] * 1e-6)))
    return s, rest, sigma, k


# ------------------------------------------------------------------ Ausgabe

def write_matrix(path: Path, corner: str, values: np.ndarray, x: np.ndarray, z: np.ndarray) -> None:
    """CSV: erste Zeile die x-Werte, erste Spalte die zweite Achse; leere Zelle = kein Messwert."""
    out = io.StringIO()
    w = csv.writer(out, lineterminator="\n")
    if corner.startswith(("=", "+", "-", "@")):
        corner = "'" + corner
    w.writerow([corner] + [f"{v:.10g}" for v in x])
    for v, row in zip(values, z):
        w.writerow([f"{v:.10g}"] + ["" if not np.isfinite(c) else f"{c:.10g}" for c in row])
    fileio.write_text(path, out.getvalue(), "utf-8-sig")
