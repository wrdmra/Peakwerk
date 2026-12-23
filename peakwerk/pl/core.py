"""Fluoreszenz (Photolumineszenz) ohne GUI: Emissionsmaxima, Halbwertsbreite, Stokes-Verschiebung gegen die
Absorption, relative Quantenausbeute gegen einen Standard (Einzelpunkt oder Verdünnungsreihe mit Unsicherheit),
Korrekturkurve des Detektors, Zeile für den Experimentalteil."""

from __future__ import annotations

import re
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path

import numpy as np

from ..ms.core import read_spectrum
from ..uv import core as uv
from .. import tabelle

@lru_cache(maxsize=64)
def _read(path: str, stamp: tuple) -> tuple:
    """(nm, Intensität, laut Kopf korrigiert); gemerkt, weil die Verdünnungsreihe bei jeder Eingabe alle Dateien braucht."""
    return *_load(path), corrected_in_head(path)


def load(path, correction: dict | None = None) -> tuple[np.ndarray, np.ndarray]:
    """nm (aufsteigend) und Intensität je nm. eV und cm⁻¹ laut Spaltenkopf werden mit dem Jacobi-Faktor
    zurückgerechnet. Nicht uv.load: Zählraten bis 100 würden dort als %T umgerechnet."""
    st = Path(path).stat()
    nm, y, corrected = _read(str(path), (st.st_mtime_ns, st.st_size))
    # eine laut Kopf schon korrigierte Messung wird nicht noch einmal korrigiert
    if correction and corrected is not True:
        return apply_correction(nm, y, correction)
    return nm.copy(), y.copy()


def head_corrected(path) -> bool | None:
    st = Path(path).stat()
    return _read(str(path), (st.st_mtime_ns, st.st_size))[2]


def _load(path) -> tuple[np.ndarray, np.ndarray]:
    x, y = read_spectrum(path)
    nm, factor = uv.nm_from_head(x, tabelle.column(tabelle.kopf(path), 0))
    if factor is not None:
        keep = np.isfinite(nm)
        nm, y = nm[keep], (y / factor)[keep]
        o = np.argsort(nm, kind="stable")
        nm, y = nm[o], y[o]
    return nm, y


_OTHER = (r"(baseline|background|dark|blank|excitation|inner[- ]filter|basislinien?|untergrund|blindwert|dunkel|"
          r"anregungs?)[- ]?(un)?(correct\w*|korr\w*|subtract\w*)(\s*[:=,;\t]\s*\w+)?")
_UNCORRECTED = (r"uncorrected|unkorrigiert|\b(not|nicht) (spectrally |spektral )?(corrected|korrigiert)|"
                r"(correct|korr)\w*\s*[:=,;\t]\s*(off|no|false|none|nein|aus)\b")
_CORRECTED = r"\bcorrected\b|\bkorrigiert\b|(correction|korrektur)\w*\s*[:=,;\t]\s*(on|yes|true|ja|ein|an)\b"


def corrected_in_head(path) -> bool | None:
    """Sagt der Dateikopf, dass die Emission schon spektral korrigiert ist? None = dazu steht nichts da.
    shortcut: Stichwörter und die Horiba-Spalte „S1c“; Gerätekennungen nachrüsten, wenn echte Dateien sie zeigen."""
    try:
        lines = tabelle.lines(Path(path))
    except (OSError, ValueError):
        return None
    head = []
    for ln in lines[:200]:
        if re.match(r"\s*-?\d+([.,]\d+)?([eE][+-]?\d+)?\s*([;,\t]|\s)\s*-?\d", ln):
            break
        head.append(ln)
    spalten = tabelle.kopf(path)
    y = spalten[1].label if len(spalten) > 1 else ""
    if spalten and head:
        head = head[:-1]  # Spaltennamen: nur die verwendete y-Spalte zählt
    text = re.sub(_OTHER, " ", "\n".join([*head, y]).lower())
    if re.search(_UNCORRECTED, text):
        return False
    return True if re.search(_CORRECTED, text) or re.match(r"\s*s\d?c\b", y.lower()) else None


def load_correction(path, divide: bool = False) -> dict:
    """Korrekturkurve (nm, Wert) einlesen; ``divide``: Empfindlichkeit (Signal/Wert) statt Faktor (Signal·Wert)."""
    nm, k = load(path)
    if len(nm) < 2 or not np.all(np.isfinite(k) & (k > 0)) or not np.all(np.diff(nm) > 0):
        raise ValueError("Korrekturkurve: zwei Spalten mit steigender Wellenlänge und Werten über 0 erwartet")
    return {"name": Path(path).name, "x": [float(v) for v in nm], "y": [float(v) for v in k], "divide": divide}


def apply_correction(nm: np.ndarray, y: np.ndarray, correction: dict) -> tuple[np.ndarray, np.ndarray]:
    """Kurve linear interpolieren und anwenden; was sie nicht abdeckt, fällt weg (keine Extrapolation)."""
    cx, k = np.asarray(correction["x"], float), np.asarray(correction["y"], float)
    keep = (nm >= cx[0]) & (nm <= cx[-1])
    if keep.sum() < 2:
        raise ValueError("Korrekturkurve und Spektrum überlappen nicht")
    nm, y, k = nm[keep], y[keep], np.interp(nm[keep], cx, k)
    return nm, y / k if correction.get("divide") else y * k

# Brechungsindex n(D, 20 °C) der üblichen Lösungsmittel. Gegen die Burdick-&-Jackson-Tabelle (macro.lsu.edu,
# „Refractive Index“) auf drei Stellen verglichen; Benzol steht dort nicht und ist ungeprüft.
REFRACTIVE = {"H2O": 1.333, "MeOH": 1.329, "EtOH": 1.361, "MeCN": 1.344, "CH2Cl2": 1.424, "CHCl3": 1.446,
              "THF": 1.407, "Toluol": 1.497, "Cyclohexan": 1.426, "Hexan": 1.375, "DMSO": 1.479, "DMF": 1.430,
              "Aceton": 1.359, "Dioxan": 1.422, "Benzol": 1.501, "EtOAc": 1.372}


@dataclass(frozen=True)
class Standard:
    name: str
    solvent: str
    phi: float
    n: float
    note: str = ""  # Herkunft und Streit um den Wert, als Kurzinfo am Standard
    u: float = 0.0  # Standardunsicherheit von Φ laut Quelle; 0 = keine angegeben
    warn: str = ""  # Streuung der Literatur, sichtbar unter der Auswahl


# Fluoreszenzstandards. Brouwer, Pure Appl. Chem. 2011, 83, 2213 (Tabellen 1–3), soweit nicht anders vermerkt;
# u wie dort angegeben (Chininsulfat in H2SO4: „auf ±4 % oder besser bekannt“).
STANDARDS = [
    Standard("quinine sulfate", "0.5 M H2SO4", 0.546, 1.346, u=0.022),
    Standard("quinine sulfate", "0.1 M HClO4", 0.60, 1.333, u=0.02),
    Standard("fluorescein", "0.1 M NaOH", 0.925, 1.334, u=0.015), Standard("rhodamine 6G", "EtOH", 0.95, 1.361, u=0.015),
    Standard("rhodamine 101", "EtOH", 0.913, 1.361, "Rurack, Spieles, Anal. Chem. 2011, 83, 1232 (Zusammenfassung). "
             "Unsicherheit dort nicht eingesehen; Brouwer 2011 nennt Werte von 0,90 bis 1,0."),
    Standard("9,10-diphenylanthracene", "Cyclohexan", 0.97, 1.426, u=0.03),
    Standard("coumarin 153", "EtOH", 0.53, 1.361, "0,53 wird meist Würth et al., Nat. Protoc. 2013, 8, 1535 "
             "zugeschrieben (aus Zitaten, nicht am Original geprüft). Brouwer 2011 (Tabelle 3) nennt 0,38 (entgast, "
             "1985), Rurack und Spieles 2011 verwenden 0,544.",
             warn="Literaturwerte streuen: 0,38 bis 0,544. Quelle von 0,53 nicht am Original geprüft."),
    Standard("cresyl violet", "MeOH", 0.54, 1.329, u=0.03),
]

# NIR (neue nur hinten anhängen: die Sitzung speichert den Index)
_RURACK = ("Rurack, Spieles, Anal. Chem. 2011, 83, 1232: verdünnt in Ethanol, relativ zu Chininsulfat (SRM 936a) "
           "über Transferstandards. Nur die Zusammenfassung eingesehen; Anregungswellenlänge dort nicht genannt "
           "(innerhalb der Absorptionsbande anregen). Emission spektral korrigieren.")
STANDARDS += [
    Standard("IR-125 (ICG)", "EtOH", 0.132, 1.361, _RURACK + " In DMSO reichen Literaturwerte für ICG von etwa "
             "0,12 bis 0,21."),
    Standard("IR-140", "EtOH", 0.167, 1.361, _RURACK),
    Standard("IR-26", "1,2-Dichlorethan", 0.00048, 1.444,
             "Umstritten: 0,048 ± 0,002 % (Semonin et al., J. Phys. Chem. Lett. 2010, 1, 2445, absolut), 0,11 % (Hatami "
             "et al., Nanoscale 2015, 7, 133, absolut), 0,0284 % (Shen et al., Small 2025, relativ), ältere Angaben bis "
             "0,5 %. Gewählt: Semonin. Nur "
             "Zusammenfassungen eingesehen, Anregungswellenlänge nicht geprüft. Φ damit um etwa den Faktor 4 "
             "unsicher.", u=0.00002, warn="Literaturwerte streuen um den Faktor 4 (0,028 bis 0,11 %): nur "
             "Größenordnung."),
]


def maxima(x: np.ndarray, y: np.ndarray, lo: float = 250.0, rel: float = 0.1) -> list[uv.Band]:
    """Emissionsmaxima (wie UV/Vis-Banden), aufsteigend; ``lo`` schneidet Streulicht der Anregung ab."""
    x, y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
    return uv.bands(x, y, lo, rel)


def fwhm(x: np.ndarray, y: np.ndarray, peak_nm: float) -> float | None:
    """Halbwertsbreite (nm) der Bande um ``peak_nm`` durch lineare Interpolation der Flanken."""
    x, y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
    i = int(np.argmin(np.abs(x - peak_nm)))
    half = y[i] / 2
    lo = i
    while lo > 0 and y[lo] > half:
        lo -= 1
    hi = i
    while hi < len(y) - 1 and y[hi] > half:
        hi += 1
    if y[lo] > half or y[hi] > half:
        return None
    a = np.interp(half, [y[lo], y[lo + 1]], [x[lo], x[lo + 1]])
    b = np.interp(half, [y[hi], y[hi - 1]], [x[hi], x[hi - 1]])
    return float(b - a)


def integral(x: np.ndarray, y: np.ndarray, lo: float = 0.0, hi: float = 1e9) -> float:
    """Integrierte Emission im Bereich ``lo``–``hi`` nm (Streulicht der Anregung ausschließen)."""
    x, y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
    m = (x >= lo) & (x <= hi)
    return float(np.trapezoid(y[m], x[m])) if m.sum() > 1 else 0.0


def stokes(abs_nm: float, em_nm: float) -> float:
    """Stokes-Verschiebung in cm⁻¹."""
    return 1e7 / abs_nm - 1e7 / em_nm


def quantum_yield(f: float, a: float, n: float, f_ref: float, a_ref: float, n_ref: float, phi_ref: float,
                  corrected: bool = False) -> float:
    """Relative Methode: Φ = Φref · (F/Fref) · (fref/f) · (n²/nref²) mit der Absorptanz f = 1 − 10^−A
    (genauer als A selbst; bei A ≤ 0,1 praktisch gleich). ``corrected``: f ist innerfilterkorrigiert und damit
    proportional zu A; dann gilt für die Probe A·ln 10 statt 1 − 10^−A (sonst wäre die Anregung doppelt korrigiert)."""
    sample = a * np.log(10) if corrected else 1 - 10 ** -a
    return float(phi_ref * (f / f_ref) * ((1 - 10 ** -a_ref) / sample) * (n / n_ref) ** 2)


@dataclass(frozen=True)
class Fit:
    slope: float
    u: float  # Standardunsicherheit der Steigung
    intercept: float
    dof: int
    high: int  # Punkte mit A über 0,1
    curved: bool
    offset: bool  # Achsenabschnitt deutlich von 0 verschieden (Untergrund, nicht abgezogene Leerprobe)


def fit_series(a, f) -> Fit:
    """Integrierte Emission gegen die Absorptanz 1 − 10^−A, Gerade mit freiem Achsenabschnitt (er nimmt den
    konstanten Untergrund des Lösungsmittels auf). Krümmung: quadratischer Term signifikant (95 %, ab 4 Punkten)
    und über die Spanne mehr als 1 % des Anstiegs.
    shortcut: ungewichtet, Streuung der A-Werte steckt nur in den Residuen; gewichtete Anpassung nachrüsten, wenn
    die Punkte sehr ungleich streuen."""
    from scipy.stats import t

    a, f = np.asarray(a, float), np.asarray(f, float)
    x = 1 - 10 ** -a
    if len(x) < 3 or len(np.unique(x)) < 3:
        raise ValueError("Verdünnungsreihe: mindestens drei verschiedene Absorptionswerte nötig")

    def solve(degree):
        m = np.vander(x, degree + 1)
        c = np.linalg.lstsq(m, f, rcond=None)[0]
        dof = len(x) - degree - 1
        r = f - m @ c
        cov = np.linalg.pinv(m.T @ m) * float(r @ r) / max(dof, 1)
        return c, np.sqrt(np.clip(np.diag(cov), 0, None)), dof

    (slope, b0), (u_slope, u_b0), dof = solve(1)
    if not slope > 0:
        raise ValueError("Verdünnungsreihe: die Emission steigt nicht mit der Absorption")
    scale = 1e-9 * float(np.ptp(f))  # Rundungsreste sind keine Befunde
    offset = bool(abs(b0) > max(t.ppf(0.975, dof) * u_b0, 0.02 * slope * x.max(), scale))
    curved = False
    if len(x) >= 4:
        c, u, d = solve(2)
        bend = abs(c[0]) * float(np.ptp(x)) ** 2 / 4  # größte Abweichung der Parabel von ihrer Sehne
        curved = bool(abs(c[0]) > t.ppf(0.975, d) * u[0] and bend > max(0.01 * slope * np.ptp(x), scale))
    return Fit(float(slope), float(u_slope), float(b0), dof, int((a > 0.1).sum()), curved, offset)


@dataclass(frozen=True)
class Yield:
    phi: float
    u: float  # kombinierte Standardunsicherheit
    k: float  # Erweiterungsfaktor für 95 % (Student-t mit effektiven Freiheitsgraden nach Welch-Satterthwaite)
    budget: dict  # Beitrag je Größe zu u (absolut)

    @property
    def expanded(self) -> float:
        return self.k * self.u


def quantum_yield_series(sample: Fit, ref: Fit, n: float, n_ref: float, phi_ref: float, u_phi_ref: float = 0.0,
                         u_n: float = 0.0) -> Yield:
    """Φ = Φref · (m/mref) · (n²/nref²) mit den Steigungen m; Unsicherheit nach dem Fortpflanzungsgesetz
    (relative Beiträge quadratisch addiert, n zweifach). Gleiches n für Probe und Standard = dasselbe
    Lösungsmittel: der Quotient ist dann exakt 1 und trägt nichts bei."""
    from scipy.stats import t

    phi = phi_ref * sample.slope / ref.slope * (n / n_ref) ** 2
    u_index = 0.0 if abs(n - n_ref) < 1e-9 else 2 * u_n * float(np.hypot(1 / n, 1 / n_ref))
    rel = {"Steigung Probe": sample.u / sample.slope, "Steigung Standard": ref.u / ref.slope,
           "Φ Standard": u_phi_ref / phi_ref, "Brechungsindex": u_index}
    budget = {k: float(phi * v) for k, v in rel.items()}
    u = float(np.sqrt(sum(v * v for v in budget.values())))
    inv = sum(budget[k] ** 4 / d for k, d in (("Steigung Probe", sample.dof), ("Steigung Standard", ref.dof)))
    k = float(t.ppf(0.975, u ** 4 / inv)) if inv > 0 else 1.96
    return Yield(float(phi), u, k, budget)


def pm(value: float, u: float) -> str:
    """'0.452 ± 0.013': Unsicherheit mit zwei gültigen Stellen, Wert auf dieselbe Stelle."""
    if not u > 0:
        return f"{value:.3f}"
    d = max(0, 1 - int(np.floor(np.log10(u))))
    return f"{value:.{d}f} ± {u:.{d}f}"


def _g(x: np.ndarray, mu: float, s1: float, s2: float) -> np.ndarray:
    return np.exp(-0.5 * ((x - mu) / np.where(x < mu, s1, s2)) ** 2)


def cmf(nm: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """CIE-1931-Normspektralwerte (2°) als Mehrfach-Gauß-Näherung (Wyman, Sloan, Shirley, JCGT 2013, 2, 1).
    shortcut: Näherung statt CIE-Tabelle – Weißpunkt auf 0,001 genau, schmale Linien am Spektralfarbenzug bis 0,015
    daneben; für Normgenauigkeit die CIE-Tabelle (5 nm) nachrüsten."""
    x = 1.056 * _g(nm, 599.8, 37.9, 31.0) + 0.362 * _g(nm, 442.0, 16.0, 26.7) - 0.065 * _g(nm, 501.1, 20.4, 26.2)
    y = 0.821 * _g(nm, 568.8, 46.9, 40.5) + 0.286 * _g(nm, 530.9, 16.3, 31.1)
    z = 1.217 * _g(nm, 437.0, 11.8, 36.0) + 0.681 * _g(nm, 459.0, 26.0, 13.8)
    return x, y, z


def cie(x: np.ndarray, y: np.ndarray) -> tuple[float, float] | None:
    """Farbkoordinaten (x, y) des Emissionsspektrums im Bereich 380–780 nm (Untergrund unter 0 abgeschnitten)."""
    x, y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
    m = (x >= 380) & (x <= 780)
    if m.sum() < 3:
        return None
    w = np.clip(y[m], 0, None)
    X, Y, Z = (float(np.trapezoid(w * c, x[m])) for c in cmf(x[m]))
    s = X + Y + Z
    return (X / s, Y / s) if s > 0 else None


def srgb(cx: float, cy: float) -> str:
    """Anzeigefarbe '#rrggbb' zu (x, y) bei voller Helligkeit (außerhalb des sRGB-Raums abgeschnitten)."""
    X, Z = cx / cy, (1 - cx - cy) / cy
    rgb = np.array([[3.2406, -1.5372, -0.4986], [-0.9689, 1.8758, 0.0415], [0.0557, -0.2040, 1.0570]]) @ [X, 1.0, Z]
    rgb = np.clip(rgb / max(rgb.max(), 1e-9), 0, 1)
    rgb = np.where(rgb <= 0.0031308, 12.92 * rgb, 1.055 * rgb ** (1 / 2.4) - 0.055)
    return "#" + "".join(f"{int(round(255 * v)):02x}" for v in rgb)


def excitation_match(ex: list[uv.Band], absorb: list[uv.Band], tol: float = 10.0) -> list[tuple[float, float | None]]:
    """Ordnet jedem Anregungsmaximum die nächste Absorptionsbande zu (None, wenn weiter als tol nm entfernt).

    Deckt sich das Anregungsspektrum mit der Absorption, stammt die Emission von der gemessenen Verbindung;
    fehlende Übereinstimmung deutet auf eine emittierende Verunreinigung oder Aggregate.
    """
    out = []
    for b in ex:
        near = min(absorb, key=lambda a: abs(a.nm - b.nm), default=None)
        out.append((b.nm, near.nm if near and abs(near.nm - b.nm) <= tol else None))
    return out


def exp_line(em: list[uv.Band], solvent: str = "", lam_ex: float = 0.0, stokes_cm: float | None = None,
             phi: float | None = None, standard: str = "", cie_xy: tuple[float, float] | None = None,
             ex: list[uv.Band] | None = None, phi_u: float | None = None) -> str:
    """'Fluorescence (MeCN, λex = 350 nm): λem = 452 nm, Stokes shift 6450 cm⁻¹, ΦF = 0.45 (quinine sulfate)'."""
    if not em:
        return ""
    cond = ", ".join(p for p in (solvent, f"λex = {lam_ex:.0f} nm" if lam_ex else "") if p)
    parts = ["λem = " + ", ".join(f"{b.nm:.0f}" for b in em) + " nm"]
    if ex:
        parts.append("excitation maxima " + ", ".join(f"{b.nm:.0f}" for b in ex) + " nm")
    if stokes_cm is not None:
        parts.append(f"Stokes shift {stokes_cm:.0f} cm⁻¹")
    if phi is not None and phi_u is not None:  # aus der Verdünnungsreihe, mit erweiterter Unsicherheit
        how = ", ".join(p for p in (standard, "dilution series", "95 %") if p)
        parts.append(f"ΦF = {pm(phi, phi_u)} ({how})")
    elif phi is not None:
        parts.append(f"ΦF = {phi:.2f}" + (f" ({standard})" if standard else ""))
    if cie_xy:
        parts.append(f"CIE (x, y) = ({cie_xy[0]:.2f}, {cie_xy[1]:.2f})")
    return f"Fluorescence{f' ({cond})' if cond else ''}: " + ", ".join(parts)
