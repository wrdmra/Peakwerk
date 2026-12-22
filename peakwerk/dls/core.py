"""Dynamische Lichtstreuung (DLS, Photonenkorrelationsspektroskopie) ohne GUI: Größenverteilung aus dem Geräteexport,
Kennzahlen (Mittelwert, Modus, D10/D50/D90, Span), Kumulantenanalyse der Korrelationsfunktion g2(τ) nach ISO 22412
(Z-Average, PDI) und Zeile für den Experimentalteil."""

from __future__ import annotations

import csv
import re
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from .. import tabelle

KB = 1.380649e-23  # J/K
BASES = {"intensity": "Intensität", "volume": "Volumen", "number": "Anzahl"}


@dataclass
class Data:
    d: np.ndarray = field(default_factory=lambda: np.zeros(0))  # Durchmesser der Größenklassen in nm
    dist: dict[str, np.ndarray] = field(default_factory=dict)  # Anteil in % je Gewichtung (Schlüssel aus BASES)
    tau: np.ndarray | None = None  # Verzögerungszeit in s
    g2: np.ndarray | None = None  # normierte Intensitätskorrelation g2(τ), Grundlinie 1
    std: dict[str, np.ndarray] = field(default_factory=dict)  # Standardabweichung zu ``dist`` (%), falls in der Datei


@dataclass(frozen=True)
class Stats:
    mean: float  # gewichteter arithmetischer Mittelwert (nm)
    mode: float
    d10: float
    d50: float
    d90: float

    @property
    def span(self) -> float:
        """Breite der Verteilung: (D90 − D10)/D50."""
        return (self.d90 - self.d10) / self.d50


@dataclass(frozen=True)
class Cumulants:
    z: float  # Z-Average (hydrodynamischer Durchmesser) in nm
    pdi: float
    gamma: float  # mittlere Abklingrate Γ in 1/s
    beta: float  # Kohärenzfaktor (Achsenabschnitt von g2 − 1)
    coef: tuple[float, float, float]  # ln(g2 − 1) = c0 + c1·τ + c2·τ²
    tau_max: float  # letzter ausgewerteter Punkt (s)

    def g2_fit(self, tau: np.ndarray) -> np.ndarray:
        c0, c1, c2 = self.coef
        return 1 + np.exp(c0 + c1 * tau + c2 * tau ** 2)


def _role(name: str) -> str | None:
    n = name.lower()
    if any(k in n for k in ("delay", "time", "tau", "τ", "zeit", "lag")):
        return "tau"
    if any(k in n for k in ("corr", "korrel", "g2", "g(2)")):
        return "g2"
    if any(k in n for k in ("intens",)):
        return "intensity"
    if any(k in n for k in ("vol",)):
        return "volume"
    if any(k in n for k in ("number", "num", "anzahl", "zahl")):
        return "number"
    if any(k in n for k in ("size", "d.nm", "diam", "durchm", "größe", "groesse", "nm")):
        return "d"
    return None


def _tau_scale(name: str) -> float:
    """Einheit der Verzögerungszeit aus dem Spaltenkopf, z. B. „Correlation Delay Times (µs)“."""
    unit = " ".join(re.findall(r"[(\[]([^)\]]*)[)\]]", name)).strip().lower()
    for u, f in (("ns", 1e-9), ("µs", 1e-6), ("μs", 1e-6), ("us", 1e-6), ("ms", 1e-3), ("s", 1.0)):
        if u in unit:
            return f
    return 1e-6  # shortcut: ohne Einheit µs wie beim Zetasizer, bei anderen Geräten Einheit im Kopf verlangen


def _num(s: str, comma: bool) -> float:
    s = s.strip().strip('"')
    if comma:
        s = s.replace(",", ".")
    try:
        return float(s)
    except ValueError:
        return np.nan


def _rowwise(lines: list[str], row: int, name: str) -> tuple[np.ndarray, list[str]] | None:
    """Zeilenweiser Zetasizer-Export (je Messung eine Zeile, Spalten „Sizes[1] (d.nm)“ … „Sizes[70]“, „Intensity[1]“,
    „Correlation Delay Times[1] (µs)“, „Correlation Data[1]“ …, Trenner Tab, ; oder ,): Messung ``row`` (0 = erste)
    wird in das Spaltenformat umgesetzt. ``None``, wenn die Kopfzeile keine nummerierten Spalten hat."""
    def split(ln: str, sep: str) -> list[str]:
        return next(csv.reader([ln], delimiter=sep))

    for i, ln in enumerate(lines):
        sep = "\t" if "\t" in ln else ";" if ";" in ln else ","
        head = split(ln, sep)
        if sum(bool(re.search(r"\[\d+\]", h)) for h in head) >= 3:
            break
    else:
        return None
    body = lines[i + 1:]
    if not body:
        raise ValueError(f"{name}: Kopfzeile mit nummerierten Spalten, aber keine Messzeile")
    if not 0 <= row < len(body):
        raise ValueError(f"{name}: Messung {row + 1} angefordert, Datei enthält {len(body)}")
    cells = split(body[row], sep)
    if len(cells) < len(head):
        raise ValueError(f"{name}: Messzeile hat weniger Spalten als die Kopfzeile")
    comma = sep != ","
    groups: dict[str, dict[int, float]] = {}
    for h, c in zip(head, cells):
        m = re.search(r"\[(\d+)\]", h)
        if m:
            key = re.sub(r"\s+", " ", re.sub(r"\[\d+\]", "", h)).strip()
            groups.setdefault(key, {})[int(m.group(1))] = _num(c, comma)
    n = max(max(g) for g in groups.values())
    a = np.full((n, len(groups)), np.nan)
    for j, g in enumerate(groups.values()):
        for k, v in g.items():
            a[k - 1, j] = v
    return a, list(groups)


def _block_head(lines: list[str]) -> list[int]:
    """Startspalten der Blöcke „Size | Mean | Std Dev“ (zweite Kopfzeile „d.nm | Number % | …“), sonst []."""
    if len(lines) < 2:
        return []
    head, unit = ([c.strip().lower() for c in ln.split("\t")] for ln in lines[:2])
    return [j for j, h in enumerate(head) if h == "size" and j < len(unit) and unit[j] == "d.nm"
            and head[j + 1:j + 2] == ["mean"]]


def _blocks(lines: list[str], name: str) -> Data | None:
    """Tabellenexport des Zetasizers: eine Verteilung auf mehrere nebeneinanderstehende Spaltenblöcke verteilt."""
    starts = _block_head(lines)
    if not starts:
        return None
    head, unit = (ln.split("\t") for ln in lines[:2])
    got: dict[str, list[tuple[float, float, float]]] = {}
    for j in starts:
        basis = _role(unit[j + 1]) if j + 1 < len(unit) else None
        if basis not in BASES:
            raise ValueError(f"{name}: Art der Verteilung (Number/Volume/Intensity) nicht erkannt")
        has_std = head[j + 2:j + 3] and head[j + 2].strip().lower() == "std dev"
        for ln in lines[2:]:
            c = ln.split("\t") + [""] * (j + 3)
            d, p = _num(c[j], True), _num(c[j + 1], True)
            if np.isfinite(d) and d > 0 and np.isfinite(p):
                got.setdefault(basis, []).append((d, p, _num(c[j + 2], True) if has_std else np.nan))
    out = Data()
    for basis, rows in got.items():
        a = np.array(sorted(rows))
        if len(out.d) and not np.array_equal(out.d, a[:, 0]):
            raise ValueError(f"{name}: Verteilungen mit verschiedenen Größenklassen")
        total = a[:, 1].sum()
        if total > 0:
            out.d = a[:, 0]
            out.dist[basis] = 100 * a[:, 1] / total
            if np.isfinite(a[:, 2]).all():
                out.std[basis] = 100 * a[:, 2] / total
    if not out.dist:
        raise ValueError(f"{name}: Größenklassen ohne Anteile")
    return out


def sniff(path: Path) -> bool:
    """True nur für den Blockexport des Zetasizers (eindeutige Kopfzeilen); wirft nie."""
    try:
        if Path(path).suffix.lower() not in (".txt", ".csv"):
            return False
        with open(path, encoding="utf-8-sig", errors="replace") as f:
            return bool(_block_head([f.readline().rstrip("\n"), f.readline().rstrip("\n")]))
    except OSError:
        return False


def load(path: str | Path, row: int = 0) -> Data:
    """Liest einen CSV/TXT-Export der Größenverteilung und/oder der Korrelationsfunktion.

    Spaltenköpfe wie beim Malvern-Zetasizer-Export („Size Classes (d.nm)“, „Intensity (Percent)“,
    „Volume (Percent)“, „Number (Percent)“, „Correlation Delay Times (µs)“, „Correlation Data“); ungleich lange
    Spalten (Verteilung und Korrelogramm in einer Datei) sind erlaubt. Ohne Kopf: Durchmesser, Intensität,
    Volumen, Anzahl. Zusätzlich der zeilenweise Datensatzexport (je Messung eine Zeile, nummerierte Spalten
    „Sizes[1] …“); ``row`` wählt die Messung (0 = erste).
    shortcut: Zeilenexport nur aus der Beschreibung des Formats nachgebaut (Spaltennamen werden nach Schlüsselwort
    erkannt, nicht nach fester Liste); mit echter Gerätedatei prüfen.
    """
    lines = [ln for ln in tabelle.read_text(path).splitlines() if ln.strip()]
    if blocks := _blocks(lines, Path(path).name):
        return blocks
    rw = _rowwise(lines, row, Path(path).name)
    if rw:
        a, head = rw
        width = a.shape[1]
    else:
        data_lines = [ln for ln in lines if re.match(r"^\s*[-+]?\.?\d", ln)]
        if not data_lines:
            raise ValueError(f"{Path(path).name}: keine Zahlenwerte gefunden")
        first = data_lines[0]
        sep = "\t" if "\t" in first else ";" if ";" in first else "," if "," in first else None
        comma = sep != ","  # Dezimalkomma nur, wenn das Komma nicht trennt
        i0 = lines.index(first)
        head = lines[i0 - 1].split(sep) if i0 else []
        if not head and len(data_lines) > 500:  # shortcut: DLS-Geräte liefern höchstens wenige hundert Klassen
            raise ValueError(f"{Path(path).name}: ohne Kopfzeile und mit so vielen Punkten keine Größenverteilung "
                             "(sieht nach einem Spektrum aus)")
        rows = [[_num(c, comma) for c in ln.split(sep)] for ln in lines[i0:]]
        width = max(len(r) for r in rows)
        a = np.array([r + [np.nan] * (width - len(r)) for r in rows])
    roles = [_role(h) for h in head] if head else ["d", "intensity", "volume", "number"][:width]
    cols: dict[str, tuple[int, str]] = {}
    for j, r in enumerate(roles[:width]):
        if r and r not in cols:
            cols[r] = (j, head[j] if head else "")
    out = Data()
    if "d" in cols:
        d = a[:, cols["d"][0]]
        m = np.isfinite(d) & (d > 0)
        out.d = d[m]
        for k in BASES:
            if k in cols:
                p = np.nan_to_num(a[m, cols[k][0]])
                if p.sum() > 0:
                    out.dist[k] = 100 * p / p.sum()
        if not out.dist:
            raise ValueError(f"{Path(path).name}: Größenklassen ohne Intensitäts-, Volumen- oder Anzahlspalte")
    if "tau" in cols and "g2" in cols:
        t, g = a[:, cols["tau"][0]] * _tau_scale(cols["tau"][1]), a[:, cols["g2"][0]]
        m = np.isfinite(t) & np.isfinite(g) & (t > 0)
        t, g = t[m], g[m]
        if len(g) and np.median(g[-max(1, len(g) // 10):]) < 0.5:
            g = g + 1  # Zetasizer exportiert g2 − 1 (Grundlinie 0)
        out.tau, out.g2 = t, g
    if not len(out.d) and out.tau is None:
        raise ValueError(f"{Path(path).name}: weder Größenverteilung noch Korrelationsfunktion erkannt")
    return out


SHARE = {"intensity": "Intensitätsanteil / %", "volume": "Volumenanteil / %", "number": "Zahlenanteil / %"}


@dataclass
class Fit:
    kind: str  # "gauss" (linear in d) oder "lognormal"
    height: float  # Anteil im Scheitel, %
    center: float  # Gauß: Lage in nm; Lognormal: Median in nm
    sigma: float  # Gauß: σ in nm; Lognormal: σ von ln d
    r2: float

    def __call__(self, d):
        d = np.asarray(d, float)
        u = d - self.center if self.kind == "gauss" else np.log(d / self.center)
        return self.height * np.exp(-u ** 2 / (2 * self.sigma ** 2))


def fit_distribution(d: np.ndarray, p: np.ndarray, kind: str = "gauss") -> tuple[Fit | None, str]:
    """Verteilungskurve durch die Klassenanteile: (Fit, '') oder (None, Grund). Ungewichtete kleinste Quadrate über
    alle Klassen (die Standardabweichung ist teils 0 und taugt nicht als Gewicht)."""
    d, p = np.asarray(d, float), np.asarray(p, float)
    o = np.argsort(d)
    d, p = d[o], p[o]
    if (p > 0).sum() < 4:
        return None, "Keine Verteilungskurve: zu wenige besetzte Größenklassen"
    from scipy.optimize import least_squares
    from scipy.signal import find_peaks

    # zweites Maximum, das sich um mehr als 10 % des größten abhebt: eine einzelne Glockenkurve wäre irreführend
    if len(find_peaks(np.concatenate([[0.0], p, [0.0]]), prominence=0.1 * p.max())[0]) > 1:
        return None, "Keine Verteilungskurve: mehrere getrennte Maxima"
    ld = np.log(d)
    w = p / p.sum()
    if kind == "gauss":
        mu = float(np.sum(w * d))
        start = [p.max(), mu, max(float(np.sqrt(np.sum(w * (d - mu) ** 2))), 1e-3 * mu)]
    else:
        mu = float(np.sum(w * ld))
        start = [p.max(), float(np.exp(mu)), max(float(np.sqrt(np.sum(w * (ld - mu) ** 2))), 1e-3)]
    res = least_squares(lambda q: Fit(kind, *q, 0.0)(d) - p, start,
                        bounds=([0, d[0], 1e-9], [np.inf, d[-1], np.inf]))
    fit = Fit(kind, *map(float, res.x), 0.0)
    fit.r2 = float(1 - np.sum((fit(d) - p) ** 2) / np.sum((p - p.mean()) ** 2))
    if fit.r2 < 0.9:
        return None, "Keine Verteilungskurve: Anpassung zu schlecht (R² < 0,9)"
    return fit, ""


def fit_curve(fit: Fit, d: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Glatte Kurve (log10 d, Anteil) auf dichtem logarithmischem Raster, nur wo sie sichtbar ist."""
    x = np.linspace(np.log10(d.min()), np.log10(d.max()), 3000)
    y = fit(10 ** x)
    m = y > 1e-3 * fit.height
    return x[m], y[m]


def mean_text(mean: float, english: bool = False) -> str:
    """Bildbeschriftung „d = 8,73 nm“ (Mittelwert Σ d·p / Σ p der gewählten Gewichtung)."""
    s = f"d = {mean:.2f} nm"
    return s if english else s.replace(".", ",")


def _edges(x: np.ndarray) -> np.ndarray:
    """Klassengrenzen zu aufsteigenden logarithmierten Klassenmitten (geometrische Mitte der Nachbarn)."""
    mid = (x[1:] + x[:-1]) / 2
    return np.concatenate([[2 * x[0] - mid[0]], mid, [2 * x[-1] - mid[-1]]])


def bins(d: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """log10-Grenzen (links, rechts) jeder Größenklasse in der Reihenfolge von ``d`` (für das Histogramm)."""
    o = np.argsort(d)
    x = np.log10(np.asarray(d, float)[o])
    e = _edges(x) if len(x) > 1 else np.array([x[0] - 0.025, x[0] + 0.025])
    lo, hi = np.empty(len(x)), np.empty(len(x))
    lo[o], hi[o] = e[:-1], e[1:]
    return lo, hi


def occupied(d: np.ndarray, p: np.ndarray) -> np.ndarray:
    """Indizes (nach d sortiert) vom ersten bis zum letzten besetzten Kanal, je eine leere Klasse daneben; die
    übrigen Nullklassen würden die Achse auf den ganzen Messbereich aufziehen."""
    o = np.argsort(d)
    i = np.nonzero(p[o] > 0)[0]
    return o[max(i[0] - 1, 0):i[-1] + 2] if len(i) else o[:0]


def cumulative(d: np.ndarray, p: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Summenkurve über die Klassengrenzen: (log10 d, Anteil unterhalb in %), wie in ``stats``."""
    lo, hi = bins(d)
    o = occupied(d, p)
    p = p * (100 / p.sum())
    return np.concatenate([[lo[o][0]], hi[o]]), np.concatenate([[0.0], np.cumsum(p[o])])


def stats(d: np.ndarray, p: np.ndarray) -> Stats | None:
    """Kennzahlen einer Verteilung (Klassenmitten ``d`` in nm, Anteile ``p``). Die Perzentile kommen aus der
    Summenkurve über die Klassengrenzen (geometrische Mitte benachbarter Klassen, also logarithmische Klassen)."""
    if not len(d) or p.sum() <= 0:
        return None
    o = np.argsort(d)
    d, p = d[o], p[o] / p.sum()
    ld = np.log(d)
    if len(d) > 1:
        e = _edges(ld)
    else:
        e = np.array([ld[0], ld[0]])
    c = np.concatenate([[0.0], np.cumsum(p)])

    def q(x: float) -> float:
        i = int(np.clip(np.searchsorted(c, x), 1, len(c) - 1))  # c[i−1] < x ≤ c[i]
        f = (x - c[i - 1]) / (c[i] - c[i - 1]) if c[i] > c[i - 1] else 0.0
        return float(np.exp(e[i - 1] + f * (e[i] - e[i - 1])))

    return Stats(float(np.sum(p * d)), float(d[np.argmax(p)]), q(0.1), q(0.5), q(0.9))


def q_vector(n: float = 1.330, lam_nm: float = 633.0, theta_deg: float = 173.0) -> float:
    """Betrag des Streuvektors q = 4πn/λ · sin(θ/2) in 1/m."""
    return 4 * np.pi * n / (lam_nm * 1e-9) * np.sin(np.radians(theta_deg) / 2)


def stokes_einstein(D: float, t_c: float = 25.0, eta_mpas: float = 0.8872) -> float:
    """Hydrodynamischer Durchmesser d = kT/(3πηD) in nm aus dem Diffusionskoeffizienten D (m²/s)."""
    return KB * (t_c + 273.15) / (3 * np.pi * eta_mpas * 1e-3 * D) * 1e9


def cumulants(tau: np.ndarray, g2: np.ndarray, t_c: float = 25.0, eta_mpas: float = 0.8872, n: float = 1.330,
              lam_nm: float = 633.0, theta_deg: float = 173.0, cutoff: float = 0.1) -> Cumulants | None:
    """Kumulantenanalyse (ISO 22412): ln(g2 − 1) = ln β − 2Γτ + μ2τ², gewichtet mit (g2 − 1), dann
    Z-Average aus D = Γ/q² über Stokes-Einstein und PDI = μ2/Γ². Vorgaben: Wasser, 25 °C, 633 nm, 173°.
    shortcut: Auswertung bis zum ersten Abfall von g2 − 1 unter ``cutoff`` (10 %) des Achsenabschnitts statt der
    gerätespezifischen Fensterwahl, Kumulanten 2. Ordnung; für schwach streuende Proben Fenster einstellbar machen."""
    o = np.argsort(tau)
    tau, y = np.asarray(tau, float)[o], np.asarray(g2, float)[o] - 1
    if len(y) < 3:
        return None
    b0 = float(np.max(y[: max(3, len(y) // 20)]))
    if b0 <= 0:
        return None
    low = np.nonzero(y <= cutoff * b0)[0]
    end = int(low[0]) if len(low) else len(y)
    t, yy = tau[:end], y[:end]
    if len(t) < 3:
        return None
    c2, c1, c0 = np.polyfit(t, np.log(yy), 2, w=yy)  # σ(ln y) ≈ σ/y: Gewicht y
    gamma = -c1 / 2
    if gamma <= 0:
        return None
    D = gamma / q_vector(n, lam_nm, theta_deg) ** 2
    return Cumulants(stokes_einstein(D, t_c, eta_mpas), float(c2 / gamma ** 2), float(gamma), float(np.exp(c0)),
                     (float(c0), float(c1), float(c2)), float(t[-1]))


def nm(d: float) -> str:
    """Durchmesser mit einer Nachkommastelle unter 100 nm, darüber ganzzahlig."""
    return f"{d:.1f}" if d < 99.95 else f"{d:.0f}"


def exp_line(st: Stats | None, cu: Cumulants | None, basis: str = "intensity", t_c: float = 25.0,
             theta_deg: float = 173.0, lam_nm: float = 633.0) -> str:
    """'DLS (25 °C, 173°, 633 nm): Z-average 101 nm, PDI 0.08; intensity-weighted mean 105 nm, mode 100 nm,
    D10/D50/D90 = 68/100/147 nm, span 0.79.'"""
    parts = []
    if cu:
        parts.append(f"Z-average {nm(cu.z)} nm, PDI {cu.pdi:.2f}")
    if st:
        parts.append(f"{basis}-weighted mean {nm(st.mean)} nm, mode {nm(st.mode)} nm, "
                     f"D10/D50/D90 = {nm(st.d10)}/{nm(st.d50)}/{nm(st.d90)} nm, span {st.span:.2f}")
    if not parts:
        return ""
    return f"DLS ({t_c:.0f} °C, {theta_deg:.0f}°, {lam_nm:.0f} nm): " + "; ".join(parts) + "."
