"""EPR ohne GUI: Ableitungsspektrum (Feld, Signal) lesen, Linien über Maximum/Minimum-Paare mit Nulldurchgang,
g-Werte aus Feld und Mikrowellenfrequenz, Linienbreite ΔBpp, Hyperfeinaufspaltung aus äquidistanten Linien,
Doppelintegral, Experimentalzeile."""

from __future__ import annotations

import os
from dataclasses import dataclass

import numpy as np
from scipy.signal import find_peaks

from ..ms.core import read_spectrum

H_MUB = 71.4477  # h/μB in mT·GHz⁻¹: g = 71,4477 · ν(GHz) / B(mT)
G_E = 2.00232
BANDS = {"X": 9.5, "Q": 34.0, "S": 3.0, "W": 94.0}


def load(path) -> tuple[np.ndarray, np.ndarray]:
    """Feld in mT (aufsteigend) und Signal. Werte über 1000 gelten als Gauß (X-Band ≈ 3400 G) und werden durch 10
    geteilt. shortcut: bei Q-/W-Band in mT (über 1000 mT) die Einheit in der Datei auf G umstellen."""
    b, y = read_spectrum(path)
    return (b / 10 if b.max() > 1000 else b), y


def g_value(b_mt: float, nu_ghz: float) -> float:
    return H_MUB * nu_ghz / b_mt


def band(nu_ghz: float) -> str:
    return min(BANDS, key=lambda k: abs(BANDS[k] - nu_ghz))


@dataclass
class Line:
    b: float  # Mitte (Nulldurchgang), mT
    g: float
    dbpp: float  # Abstand Maximum–Minimum, mT
    amp: float  # Höhe Spitze–Spitze


def lines(b: np.ndarray, y: np.ndarray, nu_ghz: float, rel: float = 0.1) -> list[Line]:
    """Je Linie ein positives Maximum und das nächste Minimum rechts davon (Ableitung einer Absorption);
    Mitte = Nulldurchgang dazwischen (linear interpoliert), sonst die Mitte der beiden."""
    b, y = np.asarray(b, dtype=float), np.asarray(y, dtype=float)
    y = np.convolve(y - np.median(y), np.ones(5) / 5, mode="same")
    span = float(y.max() - y.min()) or 1.0
    noise = float(np.median(np.abs(np.diff(y)))) / 0.6745 / np.sqrt(2) * np.sqrt(5)  # σ vor der Glättung
    prom = max(rel * span, 6 * noise)
    mx, _ = find_peaks(y, prominence=prom)
    mn, _ = find_peaks(-y, prominence=prom)
    out = []
    used: set[int] = set()
    for i in mx:
        right = [j for j in mn if j > i and j not in used]
        if not right:
            continue
        j = right[0]
        if any(i < k < j for k in mx):  # dazwischen ein weiteres Maximum: gehört zur nächsten Linie
            continue
        used.add(j)
        seg = y[i:j + 1]
        z = np.nonzero((seg[:-1] > 0) & (seg[1:] <= 0))[0]
        if len(z):
            k = i + int(z[0])
            c = b[k] + (b[k + 1] - b[k]) * y[k] / (y[k] - y[k + 1])
        else:
            c = (b[i] + b[j]) / 2
        out.append(Line(float(c), g_value(float(c), nu_ghz), float(b[j] - b[i]), float(y[i] - y[j])))
    return out


@dataclass
class Hyperfine:
    n: int  # Zahl der Linien
    a_mt: float
    a_mhz: float
    spin: float  # Kernspin I bei einem Kern: n = 2I + 1
    g_iso: float
    even: bool  # Abstände gleich (±15 %)


def hyperfine(ls: list[Line], nu_ghz: float) -> Hyperfine | None:
    """Mittlerer Linienabstand als Kopplungskonstante; g_iso aus der Mitte des Multipletts."""
    if len(ls) < 2:
        return None
    c = np.array(sorted(x.b for x in ls))
    d = np.diff(c)
    a = float(d.mean())
    g_iso = g_value(float(c.mean()), nu_ghz)
    return Hyperfine(len(c), a, a * 28.0249 * g_iso / G_E, (len(c) - 1) / 2, g_iso,
                     bool(np.all(np.abs(d - a) <= 0.15 * a)))


def double_integral(b: np.ndarray, y: np.ndarray) -> float:
    """Fläche unter der Absorption (einmal integrierte Ableitung, Untergrund linear abgezogen) – relatives Maß für
    die Spinzahl; nur zwischen Messungen gleicher Bedingungen vergleichbar."""
    b, y = np.asarray(b, dtype=float), np.asarray(y, dtype=float)
    y = y - np.linspace(np.mean(y[:10]), np.mean(y[-10:]), len(y))
    a = np.concatenate([[0], np.cumsum((y[1:] + y[:-1]) / 2 * np.diff(b))])
    a = a - np.linspace(a[0], a[-1], len(a))
    return float(np.trapezoid(a, b))


def exp_line(ls: list[Line], nu_ghz: float, conditions: str = "", hf: Hyperfine | None = None) -> str:
    """'EPR (X-band, 9.43 GHz, CH2Cl2, 298 K): g = 2.0034 (ΔBpp = 0.52 mT)' bzw. mit Multiplett
    'giso = 2.0057, A = 1.57 mT (44.0 MHz, 3 lines, I = 1)'."""
    if not ls:
        return ""
    head = ", ".join(x for x in (f"{band(nu_ghz)}-band", f"{nu_ghz:.2f} GHz", conditions.strip()) if x)
    if hf and hf.even:
        body = (f"giso = {hf.g_iso:.4f}, A = {hf.a_mt:.2f} mT ({hf.a_mhz:.1f} MHz, {hf.n} lines, "
                f"I = {hf.spin:g})")
    else:
        body = ", ".join(f"g = {x.g:.4f}" for x in ls)
        if len(ls) == 1:
            body += f" (ΔBpp = {ls[0].dbpp:.2f} mT)"
    return f"EPR ({head}): {body}"


# Rust-Port aus rust/epr-rs (alle aufgezeichneten Fälle gleich, ADR-006); ohne Build gelten die Fassungen oben.
try:  # APROGRAM_PYTHON_ONLY=1: nur Python, z. B. zum Aufzeichnen des Originals für rust-anything
    import epr_rs as _rs
except ImportError:
    _rs = None
if _rs is not None and not os.environ.get("APROGRAM_PYTHON_ONLY"):
    g_value = _rs.g_value  # noqa: F811
    band = _rs.band  # noqa: F811
    exp_line = _rs.exp_line  # noqa: F811

    def lines(b, y, nu_ghz: float, rel: float = 0.1) -> list[Line]:  # noqa: F811
        b, y = np.asarray(b, dtype=float).tolist(), np.asarray(y, dtype=float).tolist()
        return [Line(**d["attrs"]) for d in _rs.lines(b, y, nu_ghz, rel)]

    def hyperfine(ls: list[Line], nu_ghz: float) -> Hyperfine | None:  # noqa: F811
        d = _rs.hyperfine(ls, nu_ghz)
        return Hyperfine(**d["attrs"]) if d else None

    def double_integral(b, y) -> float:  # noqa: F811
        return _rs.double_integral(np.asarray(b, dtype=float).tolist(), np.asarray(y, dtype=float).tolist())
