"""Raman ohne GUI: Spektrum (Raman-Verschiebung in cm⁻¹, Intensität) lesen, Basislinie (SNIP), Banden mit relativer
Intensität und Halbwertsbreite, typische Zuordnungen, D/G-Verhältnis für Kohlenstoffe, Experimentalzeile."""

from __future__ import annotations

import re
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from .. import spc
from ..ir.core import JCAMP_EXT, jcamp_type, read_jcamp
from ..ms.core import read_spectrum
from .. import tabelle
from ..xrd.core import background


def load(path: Path, laser_nm: float = 0.0) -> tuple[np.ndarray, np.ndarray]:
    """Raman-Verschiebung in cm⁻¹ (aufsteigend) und Intensität; CSV/TXT, Thermo/Galactic SPC und JCAMP-DX."""
    ext = Path(path).suffix.lower()
    if ext == ".spc":
        s = spc.read(path)
        if s.fxtype not in (spc.RAMAN_SHIFT, spc.WAVENUMBER):
            raise ValueError("Diese SPC-Datei hat keine Raman-Verschiebung (cm⁻¹) als x-Achse.")
        o = np.argsort(s.x)
        return s.x[o], s.y[o]
    if ext in JCAMP_EXT:
        t = jcamp_type(path)
        if any(k in t for k in ("NMR", "MASS", "INFRARED", "UV")):
            raise ValueError(f"Kein Raman-JCAMP (DATA TYPE = {t}).")
        x, y, _, xu = read_jcamp(path)
        if any(k in xu for k in ("NANO", "MICRO")):
            raise ValueError("Raman-JCAMP mit Wellenlängenachse wird nicht unterstützt (erwartet 1/CM).")
        return x, y
    x, y = read_spectrum(path)
    hx = tabelle.column(tabelle.kopf(path), 0)
    if hx.q != "wavelength":
        return x, y
    laser_nm = file_laser(path) or laser_nm
    if laser_nm <= 0:
        raise ValueError("Die Datei hat Wellenlängen (nm) statt Raman-Verschiebung: Zum Umrechnen die "
                         "Laserwellenlänge im Reiter eintragen.")
    nm = x * {"um": 1000.0, "å": 0.1}.get(hx.unit, 1.0)
    shift = 1e7 / laser_nm - 1e7 / nm
    if shift.max() <= 0:
        raise ValueError("Die Wellenlängen der Datei liegen unter der Laserwellenlänge: Laserwellenlänge prüfen.")
    o = np.argsort(shift, kind="stable")
    return shift[o], y[o]


def file_laser(path: Path) -> float:
    """Anregungswellenlänge (nm), wenn der Dateikopf sie nennt („Laser: 785 nm“), sonst 0."""
    try:
        head = "\n".join(tabelle.lines(path)[:60])
    except (OSError, ValueError):
        return 0.0
    m = re.search(r"(?i)(laser|excitation|anregung)[^\n\d]{0,30}(\d{3,4}(?:[.,]\d+)?)\s*nm", head)
    return float(m.group(2).replace(",", ".")) if m else 0.0


def hint(path: Path) -> str:
    """Hinweis zur Datei (mehrere Unterspektren in SPC), sonst ''."""
    try:
        return spc.read(path).hint if Path(path).suffix.lower() == ".spc" else ""
    except (OSError, ValueError):
        return ""


def sniff(path: Path) -> bool:
    """True für Thermo/Galactic SPC mit Raman-Typ (.spc) und JCAMP-DX mit ``##DATA TYPE=RAMAN …`` (.jdx/.dx/.jcamp).
    Liest nur den Anfang, wirft nie, CSV/TXT → False."""
    try:
        ext = Path(path).suffix.lower()
        if ext == ".spc":
            return spc.method(path) == "raman"
        return ext in JCAMP_EXT and "RAMAN" in jcamp_type(path)
    except Exception:  # noqa: BLE001 - sniff darf nie werfen
        return False

# Typische Raman-Banden (stark Raman-aktiv, oft IR-schwach); (von, bis, Gruppe)
GROUPS = [
    (100, 400, "Gitterschwingungen / M–Hal, M–M"),
    (400, 700, "M–O, M–N, M–S"),
    (430, 550, "S–S"),
    (570, 705, "C–S"),
    (990, 1010, "Aromat, Ringatmung (monosubst.)"),
    (1000, 1100, "Carbonat / Sulfat (sym. Streck)"),
    (1300, 1400, "Kohlenstoff D-Bande"),
    (1400, 1450, "N=N"),
    (1550, 1620, "Kohlenstoff G-Bande / Aromat C=C"),
    (1620, 1680, "C=C (Alken)"),
    (1650, 1750, "C=O"),
    (2100, 2260, "C≡C / C≡N"),
    (2550, 2600, "S–H"),
    (2600, 2750, "Kohlenstoff 2D-Bande"),
    (2800, 3100, "C–H"),
    (3200, 3600, "O–H / N–H"),
]


def assign(nu: float) -> str:
    return ", ".join(g for lo, hi, g in GROUPS if lo <= nu <= hi)


def baseline(x: np.ndarray, y: np.ndarray, width: float = 150.0) -> np.ndarray:
    """SNIP-Untergrund (Fluoreszenz); ``width`` in cm⁻¹ breiter als jede Bande."""
    return background(x, y, width)


X_UNITS = {"cm-1": "Raman-Verschiebung / cm⁻¹", "nm": "λ / nm"}


def scattered_nm(shift_cm, laser_nm: float):
    """Raman-Verschiebung (cm⁻¹, Stokes positiv) → Wellenlänge des Streulichts in nm."""
    return 1e7 / (1e7 / laser_nm - np.asarray(shift_cm, float))


@dataclass
class Band:
    nu: float
    rel: float  # Höhe relativ zur stärksten Bande
    fwhm: float | None

    @property
    def label(self) -> str:
        return "vs" if self.rel >= 0.75 else "s" if self.rel >= 0.5 else "m" if self.rel >= 0.25 else "w"


def bands(x: np.ndarray, y: np.ndarray, lo: float = 100.0, rel: float = 0.05) -> list[Band]:
    """Maxima ab ``lo`` mit Prominenz über ``rel`` × stärkster Bande (Basislinie vorher abziehen)."""
    from scipy.signal import find_peaks, peak_widths
    x, y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
    m = x >= lo
    if m.sum() < 5:
        return []
    xs, ys = x[m], y[m]
    top = float(ys.max()) or 1.0
    idx, _ = find_peaks(ys, prominence=rel * top)
    w = peak_widths(ys, idx, rel_height=0.5)[0] if len(idx) else []
    step = float(np.median(np.abs(np.diff(xs))))
    return [Band(float(xs[i]), float(ys[i] / top), float(wi * step)) for i, wi in zip(idx, w)]


def carbon(x: np.ndarray, y: np.ndarray) -> dict | None:
    """D- (1300–1400) und G-Bande (1550–1620 cm⁻¹): Höhenverhältnis ID/IG, dazu I2D/IG, wenn eine 2D-Bande da ist.
    None, wenn eine der beiden fehlt."""
    x, y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
    def top(a, b):
        m = (x >= a) & (x <= b)
        if not m.any():
            return None
        k = int(np.argmax(y[m]))
        if k in (0, m.sum() - 1) or y[m][k] < 0.05 * y.max():  # Flanke einer anderen Bande oder zu schwach
            return None
        return float(x[m][k]), float(y[m][k])
    d, g, d2 = top(1300, 1400), top(1550, 1620), top(2600, 2750)
    noise = float(np.std(y[(x > 1800) & (x < 2200)])) if ((x > 1800) & (x < 2200)).sum() > 5 else 0.0
    if not d or not g or g[1] <= 5 * noise or d[1] <= 5 * noise:
        return None
    out = {"D": d[0], "G": g[0], "ID/IG": d[1] / g[1]}
    if d2 and d2[1] > 5 * noise:
        out["2D"], out["I2D/IG"] = d2[0], d2[1] / g[1]
    return out


def ir_compare(bs: list[Band], ir: list[float], tol: float = 10.0) -> tuple[list[float | None], str]:
    """Nächste IR-Bande (±tol cm⁻¹) zu jeder Raman-Bande und ein Hinweis zum Alternativverbot.

    Bei einem Inversionszentrum ist keine Schwingung zugleich IR- und Raman-aktiv; fallen kaum Banden zusammen,
    ist das ein Indiz (kein Beweis) für eine zentrosymmetrische Struktur.
    shortcut: nur Lagevergleich ohne Intensität oder Symmetrierassen, nachrüsten bei Bedarf an Faktorgruppenanalyse.
    """
    match = [min((i for i in ir if abs(i - b.nu) <= tol), key=lambda i: abs(i - b.nu), default=None) for b in bs]
    if not bs or not ir:
        return match, ""
    n = sum(m is not None for m in match)
    s = f"{n} von {len(bs)} Raman-Banden auch im IR (±{tol:.0f} cm⁻¹)"
    if len(bs) >= 4 and len(ir) >= 4 and n <= len(bs) // 10:
        s += " – kaum Koinzidenzen, vereinbar mit einem Inversionszentrum (Alternativverbot)"
    return match, s


def exp_line(bs: list[Band], laser_nm: float = 0.0, conditions: str = "") -> str:
    """'Raman (λexc = 532 nm, solid): ν̃ = 1580 (vs), 1350 (s), 990 (m) cm−1.' – nach Wellenzahl absteigend."""
    if not bs:
        return ""
    head = ", ".join(x for x in (f"λexc = {laser_nm:.0f} nm" if laser_nm else "", conditions.strip()) if x)
    body = ", ".join(f"{b.nu:.0f} ({b.label})" for b in sorted(bs, key=lambda b: -b.nu))
    return f"Raman{f' ({head})' if head else ''}: ν̃ = {body} cm−1."
