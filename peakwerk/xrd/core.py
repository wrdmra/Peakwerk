"""Pulverdiffraktometrie (PXRD) ohne GUI: Diffraktogramm lesen, Untergrund, Reflexe mit d-Wert (Bragg),
relativer Intensität, Halbwertsbreite und Kristallitgröße (Scherrer), Abgleich mit einem Referenzmuster."""

from __future__ import annotations

import re
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from ..ms.core import read_spectrum
from .. import tabelle

# Wellenlängen Kα1 in Å
ANODES = {"Cu Kα": 1.540598, "Co Kα": 1.788965, "Mo Kα": 0.709300, "Fe Kα": 1.936042, "Cr Kα": 2.289760,
          "Ag Kα": 0.559421}


def _zip_has(path: Path, name: str) -> bool:
    import zipfile
    try:
        with zipfile.ZipFile(path) as z:
            return name in z.namelist()
    except (OSError, zipfile.BadZipFile):
        return False


def sniff(path: Path) -> bool:
    """Eindeutig ein Gerätedateiformat dieser Methode (.xrdml, .brml, .rasx, .ras)? Prüft Endung und Inhalt, wirft nie.
    shortcut: Bruker .raw (RAW4.00) ist hier bewusst False, weil load() es nicht liest (siehe load)."""
    try:
        p = Path(path)
        suf = p.suffix.lower()
        if suf == ".xrdml":
            return b"xrdMeasurements" in p.open("rb").read(4096)
        if suf == ".brml":
            return _zip_has(p, "Experiment0/RawData0.xml")
        if suf == ".rasx":
            return _zip_has(p, "Data0/Profile0.txt")
        if suf == ".ras":
            return b"*RAS_" in p.open("rb").read(4096)
    except OSError:
        pass
    return False


def _nearest_anode(lam: float | None) -> str | None:
    """Anode, deren Kα1 höchstens 0,005 Å von ``lam`` abweicht (Cu: 1,5406 aus den Dateien)."""
    if not lam:
        return None
    k = min(ANODES, key=lambda a: abs(ANODES[a] - lam))
    return k if abs(ANODES[k] - lam) < 0.005 else None


def _float(el, tag: str, ns: str = "") -> float | None:
    e = el.find(f".//{ns}{tag}")
    try:
        return float(e.text) if e is not None and e.text else None
    except ValueError:
        return None


def _read_xrdml(path: Path):
    import xml.etree.ElementTree as ET
    root = ET.parse(path).getroot()
    ns = root.tag[:root.tag.index("}") + 1] if root.tag.startswith("{") else ""
    # shortcut: nur die erste Messung/Scan der Datei, mehrere Scans in einer Datei bei Bedarf einzeln anbieten
    dp = root.find(f".//{ns}scan/{ns}dataPoints")
    if dp is None:
        raise ValueError("Keine Messdaten (dataPoints) in der .xrdml-Datei.")
    pos = next((p for p in dp.findall(f"{ns}positions") if p.get("axis", "").lower() in ("2theta", "2-theta")), None)
    it = dp.find(f"{ns}intensities")
    if it is None:
        it = dp.find(f"{ns}counts")
    if pos is None or it is None or not (it.text or "").strip():
        raise ValueError("Die .xrdml-Datei enthält keinen 2θ-Scan (Achse 2Theta mit Intensitäten).")
    y = np.array(it.text.split(), dtype=float)
    lst = pos.find(f"{ns}listPositions")
    if lst is not None:
        tt = np.array(lst.text.split(), dtype=float)
    else:
        a, b = _float(pos, "startPosition", ns), _float(pos, "endPosition", ns)
        if a is None or b is None:
            raise ValueError("2θ-Start/-Ende fehlen in der .xrdml-Datei.")
        tt = np.linspace(a, b, len(y))
    if len(tt) != len(y):
        raise ValueError("Zahl der 2θ-Werte und Intensitäten stimmt nicht überein.")
    t = _float(dp, "commonCountingTime", ns)
    sigma = None
    if t and it.get("unit", "counts") == "counts":
        # shortcut: σ = √N ohne Abschwächerfaktoren; nur wenn die Datei Zählwerte und Messzeit nennt
        sigma = np.sqrt(np.maximum(y, 1)) / t
        y = y / t  # Impulse pro Sekunde, vergleichbar zwischen Messungen
    return tt, y, _float(root, "kAlpha1", ns), sigma


def _read_brml(path: Path):
    import re
    import xml.etree.ElementTree as ET
    import zipfile
    try:
        with zipfile.ZipFile(path) as z:
            raw = ET.fromstring(z.read("Experiment0/RawData0.xml"))
            lam = None
            if "Experiment0/MeasurementContainer.xml" in z.namelist():
                m = re.search(rb'<WaveLength Unit="[^"]*" Value="([0-9.]+)"', z.read("Experiment0/MeasurementContainer.xml"))
                lam = float(m.group(1)) if m else None
    except (KeyError, zipfile.BadZipFile, ET.ParseError) as e:
        raise ValueError(f"Keine gültige Bruker-.brml-Datei: {e}") from e
    # shortcut: nur die erste DataRoute (Originaldaten); Spalten nach DataViews: Zeit, Absorption, Scanachsen, …, Zähler
    route = raw.find(".//DataRoute")
    fields = [f.get("FieldName") for f in route.iter("FieldDefinitions")]
    if "TwoTheta" not in fields:
        raise ValueError("Die .brml-Datei enthält keine 2θ-Achse.")
    rec = next((v for v in route.iter("RawDataView") if v.get("MeasuredDataIndex") is not None), None)
    if rec is None:
        raise ValueError("Die .brml-Datei enthält keinen Zähler (RecordedRawDataView).")
    ci, ti = int(rec.get("Start")), fields.index("TwoTheta") + 2
    rows = [d.text.split(",") for d in route.iter("Datum")]
    try:
        a = np.array([[float(r[0]), float(r[ti]), float(r[ci])] for r in rows])
    except (ValueError, IndexError) as e:
        raise ValueError("Die Messpunkte der .brml-Datei sind nicht lesbar.") from e
    if len(a) < 2:
        raise ValueError("Zu wenige Messpunkte in der .brml-Datei.")
    time = np.where(a[:, 0] > 0, a[:, 0], 1)
    y = a[:, 2] / time  # Impulse pro Sekunde
    sigma = np.sqrt(np.maximum(a[:, 2], 1)) / time if np.all(a[:, 0] > 0) else None
    return a[:, 1], y, lam, sigma


def _read_rasx(path: Path):
    import re
    import zipfile
    try:
        with zipfile.ZipFile(path) as z:
            txt = z.read("Data0/Profile0.txt").decode("utf-8-sig")
            cond = z.read("Data0/MesurementConditions0.xml").decode("utf-8-sig") if "Data0/MesurementConditions0.xml" in z.namelist() else ""
    except (KeyError, zipfile.BadZipFile) as e:
        raise ValueError(f"Keine gültige Rigaku-.rasx-Datei: {e}") from e
    m = re.search(r"<WavelengthKalpha1>([0-9.]+)<", cond)
    # shortcut: nur Profile0 (ein Scan); 2θ-Achse wird vorausgesetzt (Spalten: Winkel, Intensität, Dämpfung)
    tt, y = _two_cols(txt.splitlines(), "Profile0.txt")
    return tt, y, float(m.group(1)) if m else None


def _two_cols(lines, what: str):
    rows = []
    for ln in lines:
        c = ln.replace(",", " ").split()
        try:
            rows.append((float(c[0]), float(c[1])))
        except (ValueError, IndexError):
            continue
    if len(rows) < 2:
        raise ValueError(f"Keine Messpunkte in {what}.")
    a = np.array(rows)
    return a[:, 0], a[:, 1]


def _read_ras(path: Path):
    import re
    txt = Path(path).read_text(encoding="latin-1")
    i, j = txt.find("*RAS_INT_START"), txt.find("*RAS_INT_END")
    if i < 0 or j < 0:
        i, j = txt.find("*RAS_DATA_START"), txt.find("*RAS_DATA_END")
    if i < 0 or j < 0:
        raise ValueError("Keine Messdaten (*RAS_DATA_START … *RAS_DATA_END) in der .ras-Datei.")
    # shortcut: nur der erste Datenblock; Dämpferfaktor (3. Spalte) wird nicht angewendet
    tt, y = _two_cols(txt[i:j].splitlines()[1:], ".ras-Datei")
    m = re.search(r'\*HW_XG_WAVE_LENGTH_ALPHA1\s+"?([0-9.]+)', txt)
    return tt, y, float(m.group(1)) if m else None


def read(path: Path, wavelength: float | None = None) -> tuple[np.ndarray, np.ndarray, dict]:
    """2θ (°), Intensität und Angaben aus dem Kopf (``wavelength`` in Å, ``anode`` falls zu ANODES passend).
    Gerätedateien: PANalytical .xrdml, Bruker .brml, Rigaku .rasx und .ras (Intensität bei xrdml/brml in Impulsen pro
    Sekunde); sonst zwei Textspalten (.xy, .csv, .txt, .dat, .asc)."""
    path = Path(path)
    suf = path.suffix.lower()
    if suf == ".raw":
        with path.open("rb") as f:
            magic = f.read(8)
        # shortcut: RAW4 nicht gelesen, Aufbau ohne offene Spezifikation nur zu erraten; nachrüsten, sobald sie vorliegt
        if magic.startswith(b"RAW4"):
            raise ValueError("Bruker-RAW (Version 4) wird nicht gelesen. In DIFFRAC.EVA/Diffrac.Suite als .xy, .brml oder "
                             ".xrdml exportieren.")
        if magic.startswith(b"RAW"):
            raise ValueError("Ältere Bruker-RAW-Versionen (vor 4) werden nicht unterstützt; als .xy exportieren.")
    reader = {".xrdml": _read_xrdml, ".brml": _read_brml, ".rasx": _read_rasx, ".ras": _read_ras}.get(suf)
    if reader is None:
        tt, y = read_spectrum(path)
        hx = tabelle.column(tabelle.kopf(path), 0)
        return (tt, y, {}) if hx.q not in ("d", "q") else _to_two_theta(path, tt, y, hx, wavelength)
    try:
        tt, y, lam = reader(path)[:3]
    except (OSError, ValueError):
        raise
    except Exception as e:  # defektes XML/Zip/Zahlen: einheitlich als Dateifehler melden
        raise ValueError(f"{path.name} ist keine lesbare {suf}-Datei ({e}).") from e
    o = np.argsort(tt)
    info = {"wavelength": lam, "anode": _nearest_anode(lam)}
    return tt[o], y[o], {k: v for k, v in info.items() if v}


def counting_sigma(path: Path) -> np.ndarray | None:
    """σ = √N/t je Punkt in der Reihenfolge von ``read``; None, wenn die Datei keine Zählwerte mit Messzeit nennt."""
    reader = {".xrdml": _read_xrdml, ".brml": _read_brml}.get(Path(path).suffix.lower())
    if reader is None:
        return None
    tt, _, _, sigma = reader(Path(path))
    return None if sigma is None else sigma[np.argsort(tt)]


def file_wavelength(path: Path) -> float | None:
    """Wellenlänge in Å, die der Dateikopf nennt („Wavelength = 1.5406“, „Cu Kα“), sonst None."""
    try:
        head = "\n".join(tabelle.lines(path)[:60])
    except (OSError, ValueError):
        return None
    if m := re.search(r"(?i)(wavelength|wellenl\w*|lambda|λ)[^\n\d]{0,20}([0-2][.,]\d{3,6})", head):
        return float(m.group(2).replace(",", "."))
    return next((lam for name, lam in ANODES.items() if re.search(rf"(?i){name.split()[0]}[- ]?k[- ]?(α|a|alpha)\b", head)),
                None)


def _to_two_theta(path, v, y, hx, wavelength) -> tuple[np.ndarray, np.ndarray, dict]:
    """d- bzw. Q-Spalte → 2θ (Bragg: sin θ = λ/2d = Qλ/4π) mit der Wellenlänge der Datei, sonst der eingestellten."""
    named = file_wavelength(path)
    lam = named or wavelength or ANODES["Cu Kα"]
    with np.errstate(divide="ignore", invalid="ignore"):
        if hx.q == "d":
            s = lam / (2 * v * (10.0 if hx.unit == "nm" else 1.0))
        else:
            s = v * (0.1 if hx.unit == "1/nm" else 1.0) * lam / (4 * np.pi)
    keep = (s > 0) & (s <= 1)
    if keep.sum() < 2:
        raise ValueError(f"{Path(path).name}: d- bzw. Q-Werte passen nicht zur Wellenlänge {lam:.4f} Å.")
    tt = 2 * np.degrees(np.arcsin(s[keep]))
    o = np.argsort(tt, kind="stable")
    info = {"from": hx.q, "converted_with": lam, "assumed": not named}
    if named:
        info.update(wavelength=named, anode=_nearest_anode(named))
    return tt[o], y[keep][o], {k: v for k, v in info.items() if v is not None}


def load(path: Path, wavelength: float | None = None) -> tuple[np.ndarray, np.ndarray]:
    """2θ (°) und Intensität, siehe ``read``."""
    return read(path, wavelength)[:2]


def background(tt: np.ndarray, y: np.ndarray, width_deg: float = 3.0) -> np.ndarray:
    """Untergrund nach SNIP (Ryan 1988): jeder Punkt höchstens der Mittelwert seiner Nachbarn im Abstand p,
    p = 1 … halbe Fensterbreite ``width_deg`` (breiter als jeder Reflex); folgt gekrümmtem Untergrund bis zum Rand."""
    from scipy.ndimage import uniform_filter1d
    step = float(np.median(np.diff(tt))) or 0.02
    m = min(max(2, int(width_deg / step / 2)), (len(y) - 1) // 2)
    b = uniform_filter1d(y.astype(float), 5, mode="nearest")  # Rauschen glätten, sonst liegt b am Rauschboden
    for p in range(1, m + 1):
        mid = np.empty_like(b)
        mid[p:-p] = (b[:-2 * p] + b[2 * p:]) / 2
        mid[:p], mid[-p:] = b[:p], b[-p:]
        b = np.minimum(b, mid)
    return b


def d_spacing(two_theta: float, wavelength: float) -> float:
    """Bragg: d = λ / (2 sin θ), in Å."""
    return wavelength / (2 * np.sin(np.radians(two_theta / 2)))


def scherrer(two_theta: float, fwhm_deg: float, wavelength: float, k: float = 0.9, instrument_deg: float = 0.0) -> float | None:
    """Kristallitgröße in nm: K·λ / (β·cos θ), β = √(FWHM² − Gerätebreite²) im Bogenmaß."""
    b2 = fwhm_deg ** 2 - instrument_deg ** 2
    if b2 <= 0:
        return None
    return k * wavelength / 10 / (np.radians(np.sqrt(b2)) * np.cos(np.radians(two_theta / 2)))


@dataclass
class Reflex:
    two_theta: float
    d: float  # Å
    height: float  # über dem Untergrund
    rel: float  # % des stärksten
    fwhm: float  # ° 2θ
    size_nm: float | None


def reflexes(tt: np.ndarray, y: np.ndarray, wavelength: float = ANODES["Cu Kα"], min_rel: float = 2.0,
             instrument_deg: float = 0.0, k: float = 0.9, *, background_curve=None) -> list[Reflex]:
    """Reflexe über ``min_rel`` % des stärksten (nach Untergrundabzug), mit Schwerpunkt der oberen Hälfte als Lage."""
    from scipy.signal import find_peaks, peak_widths
    tt, y = np.asarray(tt, dtype=float), np.asarray(y, dtype=float)
    net = y - (background(tt, y) if background_curve is None else background_curve)
    if len(net) < 5 or net.max() <= 0:
        return []
    noise = 1.4826 * float(np.median(np.abs(np.diff(net)))) / np.sqrt(2)
    idx, _ = find_peaks(net, height=max(min_rel / 100 * net.max(), 5 * noise), prominence=3 * noise)
    if not len(idx):
        return []
    w, _, left, right = peak_widths(net, idx, rel_height=0.5)
    step = np.interp(idx, np.arange(len(tt) - 1), np.diff(tt))
    top = float(net[idx].max())
    out = []
    for i, wi, a, b, st in zip(idx, w, left, right, step):
        lo, hi = int(np.floor(a)), int(np.ceil(b)) + 1
        x = float(np.average(tt[lo:hi], weights=np.clip(net[lo:hi] - net[i] / 2, 0, None) + 1e-12))
        fw = float(wi * st)
        out.append(Reflex(x, d_spacing(x, wavelength), float(net[i]), 100 * float(net[i]) / top, fw,
                          scherrer(x, fw, wavelength, k, instrument_deg)))
    return out


@dataclass
class Match:
    two_theta: float  # Referenz
    found: float | None  # gemessene Lage, None = fehlt
    rel_ref: float


def compare(found: list[Reflex], ref: list[Reflex], tol: float = 0.2, min_rel: float = 10.0) -> tuple[list[Match], list[Reflex]]:
    """Referenzreflexe ≥ ``min_rel`` % gegen die gemessenen (± ``tol`` ° 2θ). Gibt die Zuordnung und die
    gemessenen Reflexe ≥ ``min_rel`` % ohne Referenz zurück (Fremdphase, Edukt)."""
    used: set[int] = set()
    matches = []
    for r in (r for r in ref if r.rel >= min_rel):
        near = [(abs(f.two_theta - r.two_theta), k) for k, f in enumerate(found) if abs(f.two_theta - r.two_theta) <= tol]
        if near:
            k = min(near)[1]
            used.add(k)
            matches.append(Match(r.two_theta, found[k].two_theta, r.rel))
        else:
            matches.append(Match(r.two_theta, None, r.rel))
    extra = [f for k, f in enumerate(found) if k not in used and f.rel >= min_rel]
    return matches, extra


def exp_line(refl: list[Reflex], anode: str = "Cu Kα", n: int = 10) -> str:
    """'PXRD (Cu Kα): 2θ = 12.35 (100), 24.80 (45), … °' – die ``n`` stärksten Reflexe, aufsteigend."""
    top = sorted(sorted(refl, key=lambda r: -r.rel)[:n], key=lambda r: r.two_theta)
    if not top:
        return ""
    return f"PXRD ({anode}): 2θ = " + ", ".join(f"{r.two_theta:.2f} ({r.rel:.0f})" for r in top) + "°"


# ------------------------------------------------------------------ Achsen (nur Darstellung)


def x_values(two_theta, unit: str, wavelength: float):
    """2θ (°) als „2θ“, „d“ (Å, = λ/(2 sin θ)) oder „Q“ (Å⁻¹, = 4π sin θ/λ = 2π/d). 2θ ≤ 0 wird NaN."""
    tt = np.asarray(two_theta, float)
    if unit == "2θ / °":
        return tt
    s = np.sin(np.radians(np.where(tt > 0, tt, np.nan) / 2))
    return wavelength / (2 * s) if unit == "d / Å" else 4 * np.pi * s / wavelength


def two_theta_from(x, unit: str, wavelength: float):
    """Umkehrung von ``x_values``."""
    x = np.asarray(x, float)
    if unit == "2θ / °":
        return x
    s = wavelength / (2 * x) if unit == "d / Å" else x * wavelength / (4 * np.pi)
    return 2 * np.degrees(np.arcsin(s))


def y_values(y, mode: str, floor: float = 1.0):
    """Intensität für Wurzel (vorzeichenerhaltend, für Referenzstriche und negative Werte nach Untergrundabzug)
    oder log10 (Werte unter ``floor`` werden auf ``floor`` gesetzt). Counts und „normiert“ bleiben unverändert."""
    y = np.asarray(y, float)
    if mode == "√Counts":
        return np.sign(y) * np.sqrt(np.abs(y))
    if mode == "logarithmisch":
        return np.log10(np.maximum(y, floor))
    return y
