"""EPR ohne GUI: Ableitungsspektrum (Feld, Signal) lesen, Linien über Maximum/Minimum-Paare mit Nulldurchgang,
g-Werte aus Feld und Mikrowellenfrequenz, Linienbreite ΔBpp, Hyperfeinaufspaltung aus äquidistanten Linien,
Doppelintegral, Experimentalzeile."""

from __future__ import annotations

import re
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from ..ms.core import read_spectrum
from .. import tabelle

H_MUB = 71.4477  # h/μB in mT·GHz⁻¹: g = 71,4477 · ν(GHz) / B(mT)
G_E = 2.00232
BANDS = {"X": 9.5, "Q": 34.0, "S": 3.0, "W": 94.0}


def _field_unit(path) -> float | None:
    """Faktor Feldeinheit → mT aus den Kopfzeilen („Field [mT]“, „B (G)“, „Magnetic Field [Gauss]“, „[T]“)."""
    for ln in reversed(tabelle.read_text(path).splitlines()):
        if re.match(r"^\s*[-+]?\.?\d", ln):
            continue  # Zahlenzeile
        cell = re.split(r"[\t;,]", ln)[0].strip().strip('"').lower()
        m = re.search(r"(?<![a-zäöüµ])(mt|g|gauss|gauß|t|tesla)(?![a-zäöüµ])", cell)
        if m:
            return {"mt": 1.0, "g": 0.1, "gauss": 0.1, "gauß": 0.1, "t": 1000.0, "tesla": 1000.0}[m.group(1)]
    return None


def _sibling(path: Path, suffix: str) -> Path | None:
    """Datei gleichen Namens mit anderer Endung (Groß-/Kleinschreibung egal)."""
    for q in Path(path).parent.iterdir():
        if q.stem == Path(path).stem and q.suffix.lower() == suffix:
            return q
    return None


def _head(path: Path, n: int = 4096) -> bytes:
    with Path(path).open("rb") as f:
        return f.read(n)


def sniff(path: Path) -> bool:
    """Bruker BES3T (.DSC/.DTA mit #DESC) oder ESP/WinEPR (.par/.spc mit Parameterdatei)? Prüft Endung, Begleitdatei und
    Inhalt, wirft nie. Eine .spc ohne passende .par (Galactic-SPC) und eine .dta ohne .dsc (Gamry) sind False."""
    try:
        p = Path(path)
        suf = p.suffix.lower()
        if suf in (".dsc", ".dta"):
            dsc = p if suf == ".dsc" else _sibling(p, ".dsc")
            return bool(dsc and _sibling(p, ".dta") and b"#DESC" in _head(dsc))
        if suf in (".par", ".spc"):
            par = p if suf == ".par" else _sibling(p, ".par")
            return bool(par and _sibling(p, ".spc") and (b"ANZ" in _head(par) or b"RES" in _head(par)))
    except OSError:
        pass
    return False


def _keyvals(text: str) -> dict[str, str]:
    out: dict[str, str] = {}
    for ln in re.split(r"[\r\n]+", text):
        k = ln.strip().split(None, 1)
        if k and not k[0].startswith(("*", "#")):
            out.setdefault(k[0], k[1].strip().strip("'") if len(k) > 1 else "")
    return out


def read(path, name: str | None = None) -> tuple[np.ndarray, np.ndarray, dict]:
    """Feld in mT, Signal und ``nu_ghz`` (Mikrowellenfrequenz aus dem Kopf, falls vorhanden). Liest Bruker BES3T
    (.DSC/.DTA), ESP/WinEPR (.par/.spc; jeweils eine der beiden Dateien genügt) sowie CSV/TXT (siehe ``load``).
    Bei 2D-Daten ``name`` aus ``measurements`` (sonst erste Spur); ``info`` nennt dann ``trace`` und ``n_traces``."""
    path = Path(path)
    suf = path.suffix.lower()
    if suf in (".dsc", ".dta"):
        return _read_bes3t(path, name)
    if suf in (".par", ".spc"):
        return _read_esp(path, name)
    b, y = load(path)
    return b, y, {}


def _traces(kv: dict, ny: int) -> list[str]:
    """Namen der Spuren eines 2D-Datensatzes, mit y-Wert, wenn die Achse linear beschrieben ist (YMIN/YWID)."""
    try:
        y0, w = float(kv["YMIN"]), float(kv["YWID"])
        if kv.get("YTYP", "IDX").upper() == "IGD":  # ungleichmäßige Achse in .YGF
            raise KeyError
    except (KeyError, ValueError):
        return [f"Spur {k + 1}" for k in range(ny)]
    unit = kv.get("YUNI", "")
    return [f"Spur {k + 1} ({y0 + w * k / (ny - 1):g} {unit})".replace(" )", ")") for k in range(ny)]


def _trace(y: np.ndarray, n: int, names: list[str], name: str | None) -> tuple[np.ndarray, dict]:
    if len(names) < 2:
        return y[:n].astype(float), {}
    k = names.index(name) if name in names else 0
    return y[k * n:(k + 1) * n].astype(float), {"trace": names[k], "n_traces": len(names)}


def measurements(path: Path) -> list[tuple]:
    """(Name, B von, bis, Punkte, "mT") je Spur eines 2D-Datensatzes, sonst []. Wirft nie."""
    if Path(path).suffix.lower() not in (".dsc", ".dta", ".par", ".spc"):
        return []
    try:
        b, _, info = read(path)
    except (OSError, ValueError):
        return []
    return [(n, float(b.min()), float(b.max()), len(b), "mT") for n in info.get("names", [])]


def _read_bes3t(path: Path, name: str | None = None):
    dsc, dta = _sibling(path, ".dsc"), _sibling(path, ".dta")
    if not dsc or not dta:
        raise ValueError("Zu einem Bruker-EPR-Spektrum gehören .DSC und .DTA im selben Ordner.")
    kv = _keyvals(dsc.read_text(encoding="latin-1"))
    try:
        n = int(kv["XPTS"])
        x0, w = float(kv["XMIN"]), float(kv["XWID"])
    except (KeyError, ValueError) as e:
        raise ValueError("Die .DSC-Datei enthält keine gültige Feldachse (XPTS/XMIN/XWID).") from e
    f = {"G": 0.1, "T": 1000.0, "MT": 1.0}.get(kv.get("XUNI", "G").upper())
    if f is None:
        raise ValueError(f"Die x-Achse ist nicht in Feldeinheiten (XUNI = {kv.get('XUNI')}); kein cw-EPR-Spektrum.")
    code = {"C": "i1", "S": "i2", "I": "i4", "F": "f4", "D": "f8"}.get(kv.get("IRFMT", "D").upper())
    if code is None or kv.get("BSEQ", "BIG").upper() not in ("BIG", "LIT"):
        raise ValueError("Datentyp (IRFMT) oder Byte-Reihenfolge (BSEQ) der .DSC-Datei nicht unterstützt.")
    dt = np.dtype(code).newbyteorder(">" if kv.get("BSEQ", "BIG").upper() == "BIG" else "<")
    ikkf = kv.get("IKKF", "REAL").upper()
    if ikkf not in ("REAL", "CPLX"):
        raise ValueError(f"Komplexformat IKKF = {ikkf} nicht unterstützt.")
    cplx = ikkf == "CPLX"
    raw = np.fromfile(dta, dtype=dt)
    # shortcut: bei komplexen Daten nur der Realteil, 2D spurweise (keine 2D-Karte, ZPTS zählt nicht mit)
    y = raw[0::2] if cplx else raw
    if len(y) < n or n < 2:
        raise ValueError("Die .DTA-Datei ist kürzer als in der .DSC angegeben.")
    try:
        ny = max(int(kv.get("YPTS", 1)), 1)
    except ValueError:
        ny = 1
    ny = min(ny, len(y) // n)  # abgebrochene Messung: nur vollständige Spuren
    names = _traces(kv, ny) if ny > 1 else []
    y, extra = _trace(y, n, names, name)
    b = (x0 + w * np.arange(n) / (n - 1)) * f
    try:
        nu = float(kv["MWFQ"]) / 1e9
    except (KeyError, ValueError):
        nu = None
    if names:
        extra["names"] = names
    return b, y, extra | ({"nu_ghz": nu} if nu and nu > 0 else {})


def _read_esp(path: Path, name: str | None = None):
    par, spc = _sibling(path, ".par"), _sibling(path, ".spc")
    if not par or not spc:
        raise ValueError("Zu einem ESP-/WinEPR-Spektrum gehören .par und .spc im selben Ordner.")
    text = par.read_text(encoding="latin-1")
    kv = _keyvals(text)
    try:
        center, sweep = float(kv["HCF"]), float(kv["HSW"])
        n = int(kv.get("ANZ") or kv["RES"])
    except (KeyError, ValueError) as e:
        raise ValueError("Die .par-Datei enthält keine gültigen Angaben HCF/HSW/ANZ(RES).") from e
    f = {"G": 0.1, "T": 1000.0, "MT": 1.0}.get(kv.get("JUN", "G").upper())
    if f is None:
        raise ValueError(f"Feldeinheit JUN = {kv.get('JUN')} nicht unterstützt.")
    # shortcut: float32 mit Byte-Reihenfolge nach „DOS Format“ (little endian), sonst big endian; nur reelle Daten
    dt = np.dtype("<f4" if text.lstrip().startswith("DOS") else ">f4")
    y = np.fromfile(spc, dtype=dt)
    if len(y) != n or n < 2:
        raise ValueError(f"Die .spc-Datei hat {len(y)} Werte, die .par-Datei nennt {n}.")
    names, extra = [], {}
    try:  # 2D: SSX Punkte je Spur, SSY Spuren
        nx, ny = int(kv["SSX"]), int(kv["SSY"])
    except (KeyError, ValueError):
        nx, ny = n, 1
    if ny > 1 and nx > 1 and nx * ny == n:
        names, n = [f"Spur {k + 1}" for k in range(ny)], nx
        y, extra = _trace(y, n, names, name)
        extra["names"] = names
    b = (center + sweep * (np.arange(n) / (n - 1) - 0.5)) * f
    try:
        nu = float(kv["MF"])
    except (KeyError, ValueError):
        nu = 0
    return b, y.astype(float), extra | ({"nu_ghz": nu} if nu > 0 else {})


def load(path) -> tuple[np.ndarray, np.ndarray]:
    """Feld in mT (aufsteigend) und Signal. Einheit der Feldspalte aus dem Kopf („[mT]“, „(G)“, „[T]“) wird nach mT
    umgerechnet (1 mT = 10 G). Ohne Einheitsangabe gelten Werte über 1000 als Gauß (X-Band ≈ 3400 G).
    Bruker-Dateien (.DSC/.DTA, .par/.spc) werden über ``read`` gelesen.
    shortcut: Rückfall ohne Einheit rät nach der Größe, bei Q-/W-Band in mT (über 1000 mT) Einheit im Kopf angeben;
    Kopfformate nur aus der Beschreibung bekannt, mit echter Gerätedatei (z. B. Bruker-ASCII-Export) prüfen."""
    if Path(path).suffix.lower() in (".dsc", ".dta", ".par", ".spc"):
        return read(path)[:2]
    b, y = read_spectrum(path)
    f = _field_unit(path)
    if f is None:
        f = 0.1 if b.max() > 1000 else 1.0
    return b * f, y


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
    from scipy.signal import find_peaks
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


# ------------------------------------------------------------------ Achsen (nur Darstellung)


def x_values(b_mt: np.ndarray, unit: str, nu_ghz: float) -> np.ndarray:
    """Feld in mT, G (1 mT = 10 G) oder („g“) als g = hν/(μB·B)."""
    b = np.asarray(b_mt, float)
    if unit == "g":
        return g_value(np.where(b > 0, b, np.nan), nu_ghz)
    return b * 10 if unit == "G" else b


def field_from(x: float, unit: str, nu_ghz: float) -> float:
    """Umkehrung von ``x_values``: Feld in mT."""
    if unit == "g":
        return float(g_value(x, nu_ghz))  # g ∝ 1/B: dieselbe Formel kehrt um
    return x / 10 if unit == "G" else x
