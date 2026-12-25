"""UV/Vis ohne GUI: Spektrum lesen (nm, Absorption oder %T), Banden (λmax), Extinktionskoeffizient nach
Lambert-Beer, Zeile für den Experimentalteil."""

from __future__ import annotations

import csv
import math
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from .. import spc
from ..ir.core import JCAMP_EXT, jcamp_type, read_jcamp
from ..ms.core import _cells, read_spectrum
from .. import tabelle


SATURATION = 3.0  # Absorption, ab der weniger als 0,1 % Licht ankommt: Werte nicht mehr verlässlich (Streulicht)


HC_EV_NM = 1239.84198  # h·c in eV·nm (CODATA 2018)
X_UNITS = {"nm": "λ / nm", "eV": "E / eV", "cm-1": "ν̃ / cm⁻¹"}
Y_UNITS = {"A": "Absorption A", "T": "Transmission %T", "eps": "ε / L mol⁻¹ cm⁻¹", "norm": "Absorption (normiert)"}


def x_from_nm(nm, unit: str):
    """Wellenlänge (nm) → nm, eV oder cm⁻¹. Alle drei Abbildungen sind ihre eigene Umkehrung (auch zurück)."""
    nm = np.asarray(nm, float)
    return nm if unit == "nm" else HC_EV_NM / nm if unit == "eV" else 1e7 / nm


def jacobian(nm, unit: str):
    """Faktor |dλ/dx| für spektrale Dichten (Emission je nm → je eV oder je cm⁻¹): λ²/hc bzw. λ²/10⁷."""
    nm = np.asarray(nm, float)
    return np.ones_like(nm) if unit == "nm" else nm ** 2 / (HC_EV_NM if unit == "eV" else 1e7)


def nm_from_head(x: np.ndarray, hx: tabelle.Spalte) -> tuple[np.ndarray, np.ndarray | None]:
    """(nm, Jacobi-Faktor der Dateiachse) für Emission und CD; Faktor None, wenn x schon Wellenlängen sind. Werte
    ≤ 0 werden NaN."""
    unit = {"energy": "eV", "wavenumber": "cm-1"}.get(hx.q)
    if not unit:
        return (x * {"um": 1000.0, "å": 0.1}[hx.unit] if hx.unit in ("um", "å") else x), None
    with np.errstate(divide="ignore", invalid="ignore"):
        nm = x_from_nm(np.where(x > 0, x, np.nan), unit)
    return nm, jacobian(nm, unit)


def y_from_a(a, unit: str, c_mol_l: float = 0.0, d_cm: float = 1.0, top: float = 1.0):
    """A = lg(I₀/I) → A, %T = 100·10^−A, ε = A/(c·d) oder A/``top``."""
    a = np.asarray(a, float)
    if unit == "T":
        return 100 * 10.0 ** -a
    if unit == "eps":
        return a / (c_mol_l * d_cm)
    return a / (top or 1.0) if unit == "norm" else a


def _cary_head(head: list[str], unit: list[str]) -> bool:
    """Cary WinUV: Zeile 1 „Name,,Name,,…“, Zeile 2 je Paar „Wavelength (nm),Abs“ bzw. „%T“."""
    pairs = [unit[i:i + 2] for i in range(0, len(unit) - 1, 2) if unit[i].strip()]
    return bool(pairs) and all(u[0].strip().lower() == "wavelength (nm)" and u[1].strip().lower() in ("abs", "%t", "%r")
                               for u in pairs) and len(head) >= 2 and not any(c.strip() for c in head[1::2])


def spectra(path: Path) -> list[tuple[str, np.ndarray, np.ndarray]]:
    """Alle Spektren einer Textdatei mit mehreren Messspalten als (Name, nm aufsteigend, Absorption); [] bei nur einem.
    Cary-WinUV-CSV: Die Einheit steht in der Kopfzeile, die %T-Erkennung an den Werten entfällt. Am Ende folgt der
    Methodentext (wird ignoriert). Andere Tabellen: ``_table``."""
    if tabelle.lookup(path):
        return _table(path)
    if Path(path).suffix.lower() == ".spc":
        return _spc_spectra(path)
    if Path(path).suffix.lower() not in (".csv", ".txt", ".dat", ".asc", ".xy"):
        return []
    rows = list(csv.reader(Path(path).read_text(encoding="cp1252", errors="replace").splitlines()))
    if len(rows) < 3 or not _cary_head(rows[0], rows[1]):
        return _table(path)
    cols: list[list[tuple[float, float]]] = [[] for _ in range(len(rows[1]) // 2)]
    for r in rows[2:]:
        got = False
        for i, c in enumerate(cols):
            try:
                v = float(r[2 * i]), float(r[2 * i + 1])
            except (ValueError, IndexError):
                continue
            got = True
            if math.isfinite(v[0]) and math.isfinite(v[1]):
                c.append(v)
        if not got:  # Leerzeile vor dem Methodentext
            break
    out: list[tuple[str, np.ndarray, np.ndarray]] = []
    for i, c in enumerate(cols):
        if len(c) < 2:
            continue
        name = (rows[0][2 * i].strip() if 2 * i < len(rows[0]) else "") or f"Spektrum {i + 1}"
        while name in [n for n, _, _ in out]:  # gleiche Namen müssen in Liste und Sitzung unterscheidbar bleiben
            name += "*"
        x, y = np.array(sorted(c)).T
        unit = rows[1][2 * i + 1].strip().lower()
        out.append((name, x, _trans(y / 100) if unit == "%t" else y))
    return out


def _spc_nm(s) -> tuple[np.ndarray, np.ndarray]:
    x, y = spc.to_nm(s), s.y
    if s.fytype == spc.TRANSMITTANCE:
        y = _trans(y)
    o = np.argsort(x)
    return x[o], to_absorbance(y[o])


def _spc_spectra(path: Path) -> list[tuple[str, np.ndarray, np.ndarray]]:
    """Unterspektren einer SPC-Datei; [] bei nur einem oder wenn sie nicht lesbar ist (``load`` meldet das).
    shortcut: höchstens 200 im UV-Reiter; größere Zeitreihen über die Karte (``karte``, bis ``SPECTRUM_MAX``)."""
    try:
        first = spc.read(path)
        n = min(first.nsub, 200)
        if n < 2:
            return []
        return [(f"Unterspektrum {i + 1}", *_spc_nm(spc.read(path, i))) for i in range(n)]
    except (OSError, ValueError):
        return []


def _float(cell: str) -> float:
    try:
        return float(cell)
    except ValueError:
        return np.nan


def _table(path: Path) -> list[tuple[str, np.ndarray, np.ndarray]]:
    """Tabelle „x | y1 | y2 …“ oder Paare „x1 | y1 | x2 | y2 …“ mit beliebiger Kopfzeile; [] bei weniger als zwei
    Messspalten."""
    head, a, pairs = table_rows(path)
    if a is None:
        return []
    spalten = tabelle.kopf(path)
    out: list[tuple[str, np.ndarray, np.ndarray]] = []
    for name, i, j in table_names(head, a.shape[1], pairs):
        m = np.isfinite(a[:, i]) & np.isfinite(a[:, j])
        if m.sum() < 2:
            continue
        while name in [k for k, _, _ in out]:
            name += "*"
        x, y = from_head(a[m, i], a[m, j], tabelle.column(spalten, i), tabelle.column(spalten, j))
        o = np.argsort(x)
        out.append((name, x[o], y[o]))
    return out if len(out) > 1 else []


def table_names(head: list[str], n: int, pairs: bool) -> list[tuple[str, int, int]]:
    """(Name, x-Spalte, y-Spalte) je Messspalte einer Tabelle aus ``table_rows``."""
    return [((head[j] if j < len(head) else "") or (head[i] if pairs and i < len(head) else "") or f"Spalte {j + 1}",
             i, j) for i, j in ([(k, k + 1) for k in range(0, n - 1, 2)] if pairs else [(0, k) for k in range(1, n)])]


def table_rows(path: Path) -> tuple[list[str], np.ndarray | None, bool]:
    """Kopfzeile, Zahlen (NaN für leere Zellen) und „Paare x|y“ einer Tabelle mit mindestens drei Spalten."""
    rez = tabelle.lookup(path)
    text = tabelle.normalized(tabelle.lines(path), rez) if rez else tabelle.decode(Path(path).read_bytes())
    head: list[str] = []
    rows: list[list[float]] = []
    for line in text.splitlines():
        cells = [c.strip() for c in _cells(line)]
        v = [_float(c) for c in cells]
        if len(v) >= 3 and np.isfinite(v[0]) and np.isfinite(v[1:]).any():
            rows.append(v)
        elif rows:  # nach den Daten folgt nur noch Text
            break
        elif len(cells) >= 3:
            head = cells
    if len(rows) < 2:
        return head, None, False
    n = max(map(len, rows))
    a = np.array([r + [np.nan] * (n - len(r)) for r in rows])
    both = np.isfinite(a[:, 0]) & np.isfinite(a[:, 2])
    pairs = n >= 4 and both.any() and np.allclose(a[both, 0], a[both, 2], atol=1.0)  # x-Spalte wiederholt sich
    return head, a, bool(pairs)


def default_name(names: list[str]) -> str:
    """Vorgewählt: das erste Spektrum, das keine Geräte-Basislinie („Baseline 100%T“) ist."""
    return next((n for n in names if "baseline" not in n.lower()), names[0])


def load(path: Path, name: str | None = None) -> tuple[np.ndarray, np.ndarray]:
    """Wellenlänge in nm (aufsteigend) und Absorption. Liegen die x-Werte über 5000, ist es eine Wellenzahl in cm⁻¹
    (wird umgerechnet; UV-Vis-NIR reicht in nm bis etwa 3300); Werte bis 130 mit Maximum über 5 gelten als %T. Auch Thermo/Galactic SPC und JCAMP-DX."""
    ext = Path(path).suffix.lower()
    if multi := spectra(path):
        by = {n: (x, y) for n, x, y in multi}
        return by[name] if name in by else by[default_name(list(by))]
    if ext == ".spc":
        return _spc_nm(spc.read(path))
    if ext in JCAMP_EXT:
        t = jcamp_type(path)
        if any(k in t for k in ("NMR", "MASS", "INFRARED", "RAMAN")):
            raise ValueError(f"Kein UV/Vis-JCAMP (DATA TYPE = {t}).")
        x, y, trans, xu = read_jcamp(path)
        # der IR-Leser rechnet nm und µm in cm⁻¹ um; Wellenzahlen und fehlende Einheit werden hier zu nm
        x = 1e7 / x if any(k in xu for k in ("NANO", "MICRO", "1/CM")) and np.all(x > 0) else x
        o = np.argsort(x)
        return x[o], to_absorbance(_trans(y[o]) if trans else y[o])
    x, y = read_spectrum(path)
    spalten = tabelle.kopf(path)
    if not any(s.q for s in spalten[:2]):  # ohne Kopfangabe genau wie bisher
        if x.max() > 5000:  # cm⁻¹ → nm
            x, y = 1e7 / x[::-1], y[::-1]
        return x, to_absorbance(y)
    x, y = from_head(x, y, tabelle.column(spalten, 0), tabelle.column(spalten, 1))
    o = np.argsort(x, kind="stable")
    return x[o], y[o]


def from_head(x: np.ndarray, y: np.ndarray, hx: tabelle.Spalte, hy: tabelle.Spalte) -> tuple[np.ndarray, np.ndarray]:
    """nm und Absorption aus den Rohspalten. Eine Angabe im Spaltenkopf schlägt die Schätzung aus dem Wertebereich;
    ohne Angabe: x über 5000 ist cm⁻¹, y-Werte bis 130 mit Maximum über 5 sind %T."""
    # über 5000 kann keine UV/Vis-Wellenlänge in nm sein, auch wenn der Kopf pauschal „nm“ sagt
    cm = hx.q == "wavenumber" or hx.q != "energy" and x.max() > 5000 and x.min() > 0
    if cm or hx.q == "energy":
        keep = x > 0
        x, y = (1e7 if cm else HC_EV_NM) / x[keep], y[keep]
    elif hx.q == "wavelength":
        x = x * {"um": 1000.0, "å": 0.1}.get(hx.unit, 1.0)
    if hy.q == "trans":
        y = -np.log10(np.clip(y / 100, 1e-4, None)) if hy.unit == "%" else _trans(y)
    elif hy.q == "abs":
        y = y / 1000 if hy.unit == "mau" else y
    else:
        y = to_absorbance(y)
    return x, y


def _trans(t: np.ndarray) -> np.ndarray:
    """Transmission (Bruchteil oder %) → Absorption."""
    t = t / 100 if t.max() > 1.5 else t
    return -np.log10(np.clip(t, 1e-4, None))


def hint(path: Path) -> str:
    """Hinweis zur Datei (mehrere Unterspektren in SPC), sonst ''."""
    try:
        return spc.read(path).hint if Path(path).suffix.lower() == ".spc" else ""
    except (OSError, ValueError):
        return ""


def sniff(path: Path) -> bool:
    """True für Thermo/Galactic SPC mit UV/Vis-Typ (.spc) und JCAMP-DX mit ``##DATA TYPE=UV/VIS …`` (.jdx/.dx/
    .jcamp), dazu die CSV von Cary WinUV. Liest nur den Anfang, wirft nie, andere CSV/TXT → False."""
    try:
        ext = Path(path).suffix.lower()
        if ext == ".spc":
            return spc.method(path) == "uv"
        if ext == ".csv":
            with open(path, encoding="cp1252", errors="replace") as f:
                head, unit = (next(csv.reader([f.readline()]), []) for _ in range(2))
            return _cary_head(head, unit)
        return ext in JCAMP_EXT and "UV" in jcamp_type(path)
    except Exception:  # noqa: BLE001 - sniff darf nie werfen
        return False


def to_absorbance(y: np.ndarray) -> np.ndarray:
    # shortcut: %T an der Größe erkannt (Maximum 5–130, Leerprobe rauscht über 100 %); bei Fehlgriffen Einheit wählbar machen
    if 5 < y.max() <= 130 and y.min() >= (-2 if y.max() > 20 else 0):
        return 2 - np.log10(np.clip(y, 1e-3, None))
    return y


@dataclass
class Band:
    nm: float
    a: float  # Absorption im Maximum
    eps: float | None = None  # L·mol⁻¹·cm⁻¹

    @property
    def lg_eps(self) -> float | None:
        return float(np.log10(self.eps)) if self.eps and self.eps > 0 else None


def bands(x: np.ndarray, y: np.ndarray, lo: float = 200.0, rel: float = 0.05) -> list[Band]:
    """Maxima oberhalb ``lo`` nm mit Prominenz ≥ ``rel`` × größte Absorption, aufsteigend nach Wellenlänge.
    Unter 200 nm absorbieren Lösungsmittel und Küvette; die Kante dort ist kein Maximum."""
    from scipy.signal import find_peaks
    x, y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
    m = x >= lo
    xs, ys = x[m], y[m]
    if len(ys) < 3:
        return []
    step = float(np.median(np.diff(xs))) or 1.0
    idx, _ = find_peaks(ys, prominence=rel * float(ys.max()), distance=max(1, int(5 / step)))
    return sorted((Band(float(xs[i]), float(ys[i])) for i in idx), key=lambda b: b.nm)


def epsilon(a: float, conc_mol_l: float, d_cm: float = 1.0) -> float:
    """Lambert-Beer: ε = A / (c · d)."""
    return a / (conc_mol_l * d_cm)


def molar(conc_mg_ml: float | None, molar_mass: float | None, conc_mol_l: float | None) -> float | None:
    """Konzentration in mol/L, entweder direkt oder aus mg/mL und Molmasse."""
    if conc_mol_l:
        return conc_mol_l
    if conc_mg_ml and molar_mass:
        return conc_mg_ml / molar_mass  # mg/mL = g/L
    return None


def exp_line(bands_: list[Band], solvent: str = "", sample: str = "") -> str:
    """'UV/Vis (MeCN): λmax (lg ε) = 254 (4.21), 310 nm (3.50).' – ohne ε nur die Wellenlängen."""
    if not bands_:
        return ""
    info = ", ".join(t for t in (sample, solvent) if t)
    head = f"UV/Vis{f' ({info})' if info else ''}: λmax"
    if all(b.lg_eps is not None for b in bands_):
        vals = [f"{b.nm:.0f} ({b.lg_eps:.2f})" for b in bands_]
        vals[-1] = vals[-1].replace(" (", " nm (", 1)
        return f"{head} (lg ε) = {', '.join(vals)}."
    return f"{head} = {', '.join(f'{b.nm:.0f}' for b in bands_)} nm."


def band_gap(x: np.ndarray, y: np.ndarray, peak_nm: float | None = None) -> float | None:
    """Optische Bandlücke (eV) aus der Absorptionskante: Wendetangente an der langwelligen Flanke der Bande bei
    ``peak_nm`` (sonst der stärksten), Schnitt mit der Grundlinie; E = 1239,84 / λ. ``None`` ohne Flanke."""
    x, y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
    i = int(np.argmin(np.abs(x - peak_nm))) if peak_nm else int(np.argmax(y))
    xs, ys = x[i:], y[i:]
    if len(xs) < 5:
        return None
    g = np.gradient(ys, xs)
    j = int(np.argmin(g))  # steilster Abfall
    if g[j] >= 0:
        return None
    base = float(np.percentile(ys, 5))
    edge = xs[j] + (base - ys[j]) / g[j]
    return float(1239.84 / edge) if edge > 0 else None


@dataclass
class Tauc:
    eg: float  # eV
    e: np.ndarray  # Photonenenergie, aufsteigend
    t: np.ndarray  # (F·hν)^n
    lo: float  # Fitbereich (eV)
    hi: float
    slope: float
    icpt: float


def kubelka_munk(a: np.ndarray) -> np.ndarray:
    """F(R) = (1−R)²/2R aus der beim Laden berechneten „Absorption“ −lg R (diffuse Reflexion in %)."""
    r = np.clip(10.0 ** -np.asarray(a, float), 1e-6, 1.0)
    return (1 - r) ** 2 / (2 * r)


def tauc(x: np.ndarray, y: np.ndarray, direct: bool = True, km: bool = False, lo: float | None = None,
         hi: float | None = None) -> Tauc | None:
    """Tauc-Auftragung (F·hν)^n gegen hν, n = 2 (direkt erlaubt) oder 1/2 (indirekt); F = Absorption oder
    Kubelka-Munk. Gerade im Bereich lo..hi (eV); ohne Bereich der Anstieg der niederenergetischsten Kante zwischen
    20 % und 70 % der Höhe – shortcut: automatische Kante nur für eine klare Kante, sonst Bereich ziehen.
    Eg = Schnitt der Geraden mit der Energieachse."""
    e = 1239.84 / np.asarray(x, float)
    f = kubelka_munk(y) if km else np.clip(np.asarray(y, float), 0, None)
    o = np.argsort(e)
    e, t = e[o], (f[o] * e[o]) ** (2.0 if direct else 0.5)
    if len(e) < 10:
        return None
    if lo is None or hi is None:
        k = max(1, len(t) // 100)
        ts = np.convolve(t, np.ones(k) / k, mode="same")
        top = float(np.percentile(ts, 98))
        above = np.nonzero(ts >= 0.7 * top)[0]
        if not len(above):
            return None
        j = int(above[0])
        i = j
        while i > 0 and ts[i - 1] >= 0.2 * top:
            i -= 1
        lo, hi = float(e[i]), float(e[j])
    m = (e >= lo) & (e <= hi)
    if m.sum() < 3:
        return None
    slope, icpt = np.polyfit(e[m], t[m], 1)
    if slope <= 0:
        return None
    return Tauc(float(-icpt / slope), e, t, float(lo), float(hi), float(slope), float(icpt))
