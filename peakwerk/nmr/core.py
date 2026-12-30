"""NMR-Rechenkern ohne GUI: Bruker-Daten laden und verarbeiten, Peaks, Integrale, Multipletts.

Die FID-Verarbeitung folgt ailsa.case.rawproc (wrdmra/nmr), behält aber das komplexe
Spektrum, damit die Phase wie in TopSpin von Hand nachgestellt werden kann.
"""

from __future__ import annotations

import datetime
import math
import re
import xml.etree.ElementTree as ET
from dataclasses import dataclass, field, replace
from pathlib import Path

import numpy as np

from . import bruker

try:  # Rust-Port aus rust/phase-rs: bitgleiche Phasen, etwa 2–3x schneller; ohne Build die Python-Fassung
    from phase_rs import acme
except ImportError:
    from .phase.acme import acme

# Restsignal des Lösungsmittels (1H, 13C) und Wasser (1H); Werte nach Fulmer et al. 2010
SOLVENTS: dict[str, dict[str, list[float]]] = {
    "cdcl3": {"1H": [7.26], "13C": [77.16], "water": [1.56]},
    "dmso": {"1H": [2.50], "13C": [39.52], "water": [3.33]},
    "cd3od": {"1H": [3.31], "13C": [49.00], "water": [4.87]},
    "acetone": {"1H": [2.05], "13C": [29.84, 206.26], "water": [2.84]},
    "c6d6": {"1H": [7.16], "13C": [128.06], "water": [0.40]},
    "cd2cl2": {"1H": [5.32], "13C": [53.84], "water": [1.52]},
    "cd3cn": {"1H": [1.94], "13C": [1.32, 118.26], "water": [2.13]},
    "d2o": {"1H": [4.79], "13C": [], "water": [4.79]},
    "thf": {"1H": [1.72, 3.58], "13C": [25.31, 67.21], "water": [2.46]},
    "dioxane": {"1H": [3.53], "13C": [66.66], "water": [2.49]},
    "pyridine": {"1H": [7.22, 7.58, 8.74], "13C": [123.87, 135.91, 150.35], "water": [4.96]},
    "tfa": {"1H": [11.50], "13C": [116.6, 164.2], "water": [11.50]},
}
# Häufige Fremdsignale (1H; Fulmer et al. 2010) je Lösungsmittel: Name → [(ppm, Aufspaltung), …], die erste Linie ist
# die Leitlinie für purity. Ein Fremdsignal zählt nur, wenn alle seine Linien mit passender Aufspaltung vorkommen
# („m“ passt auf alles); das Lösungsmittel selbst fehlt in seiner eigenen Tabelle.
IMPURITIES: dict[str, dict[str, list[tuple[float, str]]]] = {
    "cdcl3": {
        "Wasser": [(1.56, "s")], "Aceton": [(2.17, "s")], "Dichlormethan": [(5.30, "s")], "DMSO": [(2.62, "s")],
        "Methanol": [(3.49, "s")], "Benzol": [(7.36, "s")], "Silikonfett": [(0.07, "s")],
        "Acetonitril/Essigsäure": [(2.10, "s")],
        "Diethylether": [(3.48, "q"), (1.21, "t")], "Ethanol": [(3.72, "q"), (1.25, "t")],
        "Ethylacetat": [(4.12, "q"), (2.05, "s"), (1.26, "t")], "n-Hexan/Fett": [(0.88, "t"), (1.26, "m")],
        "THF": [(3.76, "m"), (1.85, "m")], "Toluol": [(2.36, "s"), (7.17, "m"), (7.25, "m")],
        "Triethylamin": [(2.53, "q"), (1.03, "t")], "DMF": [(8.02, "s"), (2.96, "s"), (2.88, "s")],
        "2-Propanol": [(4.04, "sept"), (1.22, "d")],
    },
    "dmso": {
        "Wasser": [(3.33, "s")], "Aceton": [(2.09, "s")], "Dichlormethan": [(5.76, "s")], "Methanol": [(3.16, "m")],
        "Benzol": [(7.37, "s")], "Acetonitril": [(2.07, "s")], "Diethylether": [(3.38, "q"), (1.09, "t")],
        "Ethanol": [(3.44, "m"), (1.06, "t")], "Ethylacetat": [(4.03, "q"), (1.99, "s"), (1.17, "t")],
        "n-Hexan/Fett": [(0.86, "t"), (1.25, "m")], "THF": [(3.60, "m"), (1.76, "m")],
        "Toluol": [(2.30, "s"), (7.18, "m"), (7.25, "m")], "Triethylamin": [(2.43, "q"), (0.93, "t")],
        "DMF": [(7.95, "s"), (2.89, "s"), (2.73, "s")], "2-Propanol": [(3.78, "m"), (1.04, "d")],
    },
    "cd3od": {
        "Wasser": [(4.87, "s")], "Aceton": [(2.15, "s")], "Dichlormethan": [(5.49, "s")], "DMSO": [(2.65, "s")],
        "Benzol": [(7.33, "s")], "Acetonitril": [(2.03, "s")], "Diethylether": [(3.49, "q"), (1.18, "t")],
        "Ethanol": [(3.60, "q"), (1.19, "t")], "Ethylacetat": [(4.09, "q"), (2.01, "s"), (1.24, "t")],
        "n-Hexan/Fett": [(0.90, "t"), (1.29, "m")], "THF": [(3.71, "m"), (1.87, "m")],
        "Toluol": [(2.32, "s"), (7.16, "m")], "Triethylamin": [(2.58, "q"), (1.05, "t")],
        "DMF": [(7.97, "s"), (2.99, "s"), (2.86, "s")], "2-Propanol": [(3.92, "sept"), (1.15, "d")],
    },
    "acetone": {
        "Wasser": [(2.84, "s")], "Dichlormethan": [(5.63, "s")], "DMSO": [(2.52, "s")], "Methanol": [(3.31, "m")],
        "Benzol": [(7.36, "s")], "Acetonitril": [(2.05, "s")], "Diethylether": [(3.41, "q"), (1.11, "t")],
        "Ethanol": [(3.57, "m"), (1.12, "t")], "Ethylacetat": [(4.05, "q"), (1.97, "s"), (1.20, "t")],
        "n-Hexan/Fett": [(0.88, "t"), (1.28, "m")], "THF": [(3.63, "m"), (1.79, "m")],
        "Toluol": [(2.32, "s"), (7.20, "m")], "Triethylamin": [(2.45, "q"), (0.96, "t")],
        "DMF": [(7.96, "s"), (2.94, "s"), (2.78, "s")], "2-Propanol": [(3.90, "sept"), (1.10, "d")],
    },
    "c6d6": {
        "Wasser": [(0.40, "s")], "Aceton": [(1.55, "s")], "Dichlormethan": [(4.27, "s")], "DMSO": [(1.68, "s")],
        "Methanol": [(3.07, "s")], "Diethylether": [(3.26, "q"), (1.11, "t")], "Ethanol": [(3.34, "q"), (0.96, "t")],
        "Ethylacetat": [(3.89, "q"), (1.65, "s"), (0.92, "t")], "n-Hexan/Fett": [(0.89, "t"), (1.24, "m")],
        "THF": [(3.57, "m"), (1.40, "m")], "Toluol": [(2.11, "s"), (7.02, "m")],
        "Triethylamin": [(2.40, "q"), (0.96, "t")], "DMF": [(7.63, "s"), (2.36, "s"), (1.86, "s")],
        "2-Propanol": [(3.67, "sept"), (0.95, "d")],
    },
}
IMPURITIES_CDCL3 = IMPURITIES["cdcl3"]


def impurities(spec: Spectrum, mults: list["Multiplet"], tol: float = 0.02) -> dict[int, list[str]]:
    """Multiplett-Index → mögliche Fremdsignale (Lösungsmittelreste, Fett). 1H in den Lösungsmitteln von IMPURITIES.
    shortcut: Lage und Aufspaltung, keine Intensitätsprüfung."""
    table = IMPURITIES.get(solvent_key(spec.solvent) or "") if spec.nucleus == "1H" else None
    if not table:
        return {}

    def fits(m: "Multiplet", x: float, kind: str, tol: float) -> bool:
        if kind == "m" or m.kind == "m":  # breite Bereiche: Linie muss darin liegen, nahe der Mitte
            return m.lo - tol <= x <= m.hi + tol and abs(m.center - x) < 0.08 and (kind == "m" or m.hi - m.lo < 0.1)
        return m.kind == kind and abs(m.center - x) <= tol

    out: dict[int, list[str]] = {}
    for name, lines in table.items():
        t = 0.2 if name == "Wasser" else tol  # Wasser wandert mit Konzentration und Temperatur
        found = [[i for i, m in enumerate(mults) if fits(m, x, k, t)] for x, k in lines]
        if all(found):
            for i in sorted({i for f in found for i in f}):
                out.setdefault(i, []).append(name)
    return out


_ALIASES = {"chloroform": "cdcl3", "dmso-d6": "dmso", "dmsod6": "dmso", "meod": "cd3od",
            "methanol": "cd3od", "acetone-d6": "acetone", "acetoned6": "acetone", "thf-d8": "thf",
            "dioxane-d8": "dioxane", "pyr": "pyridine", "pyridine-d5": "pyridine", "dmf": "dmf"}


def solvent_key(name: str | None) -> str | None:
    k = (name or "").strip("<> ").lower()
    k = _ALIASES.get(k, k)
    return k if k in SOLVENTS else None


EDITED = ("dept", "apt", "jmod")  # Pulsprogramme mit vorzeichenbehafteten Signalen

# Pulsprogramme mit Wasserunterdrückung: Vorsättigung (zgpr, zgcppr, noesypr1d …), Excitation Sculpting (zgesgp),
# WATERGATE (p3919gp, zggpw5), WET
_SUPPRESS = re.compile(r"pr|esgp|w5|3919|wet", re.I)
WATER_WINDOW = 1.1  # ppm; Leucin, Milchsäure, Phenylalanin (Hα 0,7–1,1 ppm vom Wasser) zeigen 65–75 % der H


def suppressed_water(spec: Spectrum) -> float | None:
    """Lage des unterdrückten Wassers (ppm), wenn das 1H-Spektrum mit Wasserunterdrückung aufgenommen wurde;
    Signale in der Nähe werden mit gesättigt und ihre Integrale sind zu klein. Sonst None."""
    key = solvent_key(spec.solvent)
    if spec.nucleus != "1H" or not _SUPPRESS.search(spec.pulprog or "") or not key:
        return None
    return SOLVENTS[key]["water"][0]


@dataclass
class Spectrum:
    """Ein 1D-Spektrum. ``complex_data`` ist ungephast; ``real`` ist das angezeigte Spektrum."""

    path: Path
    complex_data: np.ndarray
    ppm: np.ndarray
    nucleus: str
    mhz: float
    solvent: str | None
    pulprog: str
    title: str
    from_fid: bool
    ph0: float = 0.0
    ph1: float = 0.0
    pivot: int = 0
    baseline: bool = False
    lb: float | None = None  # Linienverbreiterung, wenn aus der FID verarbeitet
    proc: dict = field(default_factory=dict)  # Fensterfunktion wie in procs: WDW, LB, GB, SSB, TM1, TM2
    derived: bool = False  # berechnet (z. B. Differenz), nicht aus einem Bruker-Ordner
    series: np.ndarray | None = None  # Pseudo-2D: ungephaste Spektren je Zeit/Gradient, Zeile = delays[i]
    delays: np.ndarray | None = None  # Wartezeiten in s oder DOSY-Gradienten in T/m
    real: np.ndarray = field(init=False)
    # Rauschen zu genau diesem real-Array (update() legt ein neues an): auto_analyse fragt es ~20-mal ab
    _noise: tuple = field(default=(None, 0.0), init=False, repr=False, compare=False)

    def __post_init__(self) -> None:
        self.pivot = int(np.argmax(np.abs(self.complex_data)))  # wie TopSpin: größter Peak
        self.update()

    @property
    def hz_per_point(self) -> float:
        return abs(self.ppm[1] - self.ppm[0]) * self.mhz

    def phased(self, c: np.ndarray) -> np.ndarray:
        """Realteil von ``c`` mit der Phase dieses Spektrums (Pivot wie in TopSpin), z. B. für Serienzeilen."""
        import nmrglue as ng
        n = len(self.complex_data)
        return ng.proc_base.ps(c, p0=self.ph0 - self.ph1 * self.pivot / n, p1=self.ph1).real

    def update(self) -> None:
        """Phase (mit Pivotpunkt wie in TopSpin) und optional Basislinie anwenden."""
        y = self.phased(self.complex_data)
        if not self.baseline:
            self.real = (y - np.median(y)).astype(np.float64)
            return
        # wie TopSpin „abs“: Polynom vom Grad ABSG nur zwischen ABSF1 und ABSF2 (ppm); ohne Bereich alles, Grad 5
        p = self.proc
        region = p.get("ABSF1", 0) != p.get("ABSF2", 0)
        sl = self.window(p["ABSF1"], p["ABSF2"]) if region else slice(None)
        order = min(max(int(p.get("ABSG", 5)), 0), 5) if region else 5
        y = y.astype(np.float64)
        y[sl] -= baseline_poly(y[sl], order)
        self.real = y

    def use_topspin_phase(self) -> bool:
        """Phase aus TopSpin (PHC0/PHC1 in pdata/1/procs) auf das neu transformierte Spektrum anwenden."""
        tp = topspin_phase(self.path)
        if not tp:
            return False
        # TopSpin dreht mit entgegengesetztem Vorzeichen: exp(−i(PHC0 + PHC1·i/n))
        self.ph1 = -tp[1]
        self.ph0 = (-tp[0] - tp[1] * self.pivot / len(self.complex_data)) % 360
        self.update()
        return True

    def restore_topspin_phase(self) -> bool:
        """Zurück zur Phase aus TopSpin (pdata/1); False, wenn es für dieses Spektrum keine gibt."""
        if self.derived or not (Path(self.path) / "pdata" / "1" / "procs").is_file():
            return False
        if self.from_fid:
            return self.use_topspin_phase()
        self.ph0 = self.ph1 = 0.0  # pdata ist schon in TopSpin gephast
        self.update()
        return True

    def autophase(self) -> bool:
        """Automatische Phase (ACME). Sie ersetzt die vorhandene nur, wenn sie messbar weniger negative Fläche
        hat: eine gute TopSpin-Phase wird sonst oft schlechter. True, wenn die Phase geändert wurde."""
        old = (self.ph0, self.ph1)
        edited = self.pulprog.lower().startswith(EDITED)
        if edited:
            # Negative Fläche sagt hier nichts, und ACME würde das Vorzeichen (CH/CH3 gegen CH2/C) zerstören.
            if self.restore_topspin_phase():
                return (self.ph0, self.ph1) != old
            # shortcut: ohne TopSpin-Phase (auch JEOL/Varian) beim Laden ACME, danach nur von Hand nachphasen
            if not self.from_fid or old != (0.0, 0.0):  # verarbeitete Daten (JCAMP) sind schon gephast
                return False
        try:
            p0, p1 = acme(self.complex_data.real, self.complex_data.imag)
        except Exception:  # Rauschen allein lässt sich nicht phasen
            return False
        before = None if edited else _negative_share(self.phased(self.complex_data))
        # autops liefert die Phase am ersten Punkt; hier gilt ph0 am Pivot
        self.ph0, self.ph1 = float(p0 + p1 * self.pivot / len(self.complex_data)) % 360, float(p1)
        y = self.phased(self.complex_data)
        y = y - np.median(y)
        if y.min() < -0.5 * y.max():  # um 180° falsch herum
            self.ph0 = (self.ph0 + 180) % 360
        if self.ph0 > 180:
            self.ph0 -= 360
        if before is not None:
            after = _negative_share(self.phased(self.complex_data))
            if not (after < 0.5 * before and before - after > 0.002):
                self.ph0, self.ph1 = old
                return False
        self.update()
        return True

    def shift_reference(self, old_ppm: float, new_ppm: float) -> None:
        self.ppm = self.ppm + (new_ppm - old_ppm)

    def noise(self) -> float:
        """Rauschen: Median der Standardabweichungen von 64 Abschnitten (die meisten sind signalfrei).
        Nicht über Punktdifferenzen, weil Linienverbreiterung und Zero-Filling Nachbarpunkte koppeln."""
        # shortcut: Schreiben in real ohne update() bemerkt der Speicher nicht; dann real neu zuweisen
        if self._noise[0] is not self.real:
            self._noise = (self.real, _noise(self.real) or 1e-12)
        return self._noise[1]

    def index(self, ppm: float) -> int:
        return int(np.argmin(np.abs(self.ppm - ppm)))

    def window(self, a: float, b: float) -> slice:
        i, j = sorted((self.index(a), self.index(b)))
        return slice(i, j + 1)


def _negative_share(y: np.ndarray) -> float:
    """Anteil der negativen Fläche oberhalb von 3× Rauschen; der schlechtere Wert nach Abzug einer Basislinie vom
    Grad 1 bzw. 3, damit eine wellige Basislinie allein nichts entscheidet."""
    # shortcut: nur negative Fläche, keine Linienform; bei Bedarf Symmetrie der Linienfüße dazunehmen
    y = y.astype(np.float64)
    worst = 0.0
    for order in (1, 3):
        r = y - baseline_poly(y, order)
        n = 3 * _noise(r)
        worst = max(worst, float(np.clip(-r - n, 0, None).sum() / (np.clip(np.abs(r) - n, 0, None).sum() or 1.0)))
    return worst


def _noise(real: np.ndarray) -> float:
    return float(np.median([np.std(seg) for seg in np.array_split(real, 64)]))


def difference(a: Spectrum, b: Spectrum, k: float | None = None) -> tuple[Spectrum, float]:
    """Wie TopSpin ``sub``: a − k·b, b auf die ppm-Achse von a interpoliert (außerhalb 0). Ohne ``k`` wird b
    so skaliert, dass gemeinsame Signale (auch das Lösungsmittel) bestmöglich verschwinden (kleinste Quadrate)."""
    if a.nucleus != b.nucleus:
        raise ValueError(f"Verschiedene Kerne: {a.nucleus} und {b.nucleus}")
    order = np.argsort(b.ppm)
    yb = np.interp(a.ppm, b.ppm[order], b.real[order], left=0.0, right=0.0)
    if k is None:
        k = float(np.dot(a.real, yb) / (np.dot(yb, yb) or 1.0))
    d = (a.real - k * yb).astype(complex)
    title = f"Differenz: {a.path.parent.name}/{a.path.name} − {k:.3g} × {b.path.parent.name}/{b.path.name}"
    return replace(a, complex_data=d, ph0=0.0, ph1=0.0, baseline=False, from_fid=False, title=title,
                   proc=dict(a.proc), derived=True), k


def write_jcamp(spec: Spectrum, path: Path) -> None:
    """1D-Spektrum als JCAMP-DX 5.01 (NMR SPECTRUM, XYDATA=(X++(Y..Y)), x in Hz, y als ganze Zahlen mal YFACTOR,
    zehn Werte pro Zeile) – lesbar z. B. in MestReNova, ACD/Labs und nmrglue."""
    x = spec.ppm * spec.mhz
    y = spec.real
    yf = float(np.abs(y).max()) / 1e9 or 1.0  # ganze Zahlen bis 1e9 passen in 32 Bit
    yi = np.rint(y / yf).astype(np.int64)
    n = len(y)
    dx = (x[-1] - x[0]) / (n - 1)
    nuc = "^" + spec.nucleus
    head = [
        f"##TITLE={spec.title or f'{spec.path.parent.name} / {spec.path.name}'}",
        "##JCAMP-DX=5.01", "##DATA TYPE=NMR SPECTRUM", "##DATA CLASS=XYDATA", "##ORIGIN=Peakwerk", "##OWNER=-",
        f"##.OBSERVE FREQUENCY={spec.mhz:.6f}", f"##.OBSERVE NUCLEUS={nuc}",
        f"##.SOLVENT NAME={spec.solvent or ''}", f"##$PULPROG={spec.pulprog}",
        "##XUNITS=HZ", "##YUNITS=ARBITRARY UNITS", "##XFACTOR=1.0", f"##YFACTOR={yf:.10g}",
        f"##FIRSTX={x[0]:.6f}", f"##LASTX={x[-1]:.6f}", f"##DELTAX={dx:.10g}", f"##NPOINTS={n}",
        f"##FIRSTY={yi[0] * yf:.10g}", f"##MAXY={y.max():.10g}", f"##MINY={y.min():.10g}",
        "##XYDATA=(X++(Y..Y))",
    ]
    rows = [f"{x[0] + i * dx:.6f} " + " ".join(str(v) for v in yi[i:i + 10]) for i in range(0, n, 10)]
    Path(path).write_text("\n".join(head + rows + ["##END="]) + "\n", encoding="ascii", errors="replace")


JCAMP_SUFFIXES = (".jdx", ".dx", ".jcamp")


def is_nmr_jcamp(path: Path) -> bool:
    """JCAMP-DX-Datei mit einem NMR-Spektrum (nicht IR): ##DATA TYPE enthält NMR."""
    path = Path(path)
    if not path.is_file() or path.suffix.lower() not in JCAMP_SUFFIXES:
        return False
    with path.open(errors="replace") as f:
        for _, line in zip(range(200), f):  # der Kopf steht vor den Daten
            if line.split("=", 1)[0].replace(" ", "").upper() == "##DATATYPE":
                return "NMR" in line.upper()
    return False


def read_jcamp(path: Path) -> Spectrum:
    """1D-NMR-Spektrum aus JCAMP-DX (XYDATA oder NTUPLES mit Real-/Imaginärteil), x in Hz oder ppm."""
    import nmrglue as ng
    path = Path(path)
    dic, data = ng.jcampdx.read(str(path))

    def val(key: str, default: str = "") -> str:
        v = dic.get(key, [default])
        return (v[0] if isinstance(v, list) else str(v)).strip()

    if "FID" in val("DATATYPE").upper():
        raise ValueError("JCAMP-DX enthält eine FID, kein Spektrum")
    if isinstance(data, list):  # NTUPLES: [Realteil, Imaginärteil]
        cdata = np.asarray(data[0], float) + 1j * np.asarray(data[1], float)
    else:
        cdata = np.asarray(data, float).astype(complex)
    mhz = float(val(".OBSERVEFREQUENCY", "0") or 0)
    first, last = float(val("FIRSTX")), float(val("LASTX"))
    x = np.linspace(first, last, len(cdata))
    if val("XUNITS").upper() != "PPM":
        if not mhz:
            raise ValueError("JCAMP-DX: x-Achse in Hz, aber keine .OBSERVE FREQUENCY")
        x = x / mhz
    if x[0] < x[-1]:  # wie Bruker: links die höchste ppm
        x, cdata = x[::-1], cdata[::-1]
    return Spectrum(path=path, complex_data=cdata, ppm=x, nucleus=val(".OBSERVENUCLEUS", "1H").lstrip("^"),
                    mhz=mhz, solvent=val(".SOLVENTNAME") or None, pulprog=val("$PULPROG"), title=val("TITLE"),
                    from_fid=False)


def baseline_poly(y: np.ndarray, order: int = 5, rounds: int = 8) -> np.ndarray:
    """Polynom durch die signalfreien Punkte (iterativ: Punkte über der Kurve fallen heraus)."""
    # Legendre: gut konditioniert, deshalb genügen die Normalgleichungen (polyfit rechnet hier zehnmal so lange)
    basis = np.polynomial.legendre.legvander(np.linspace(-1, 1, len(y)), order)
    mask = np.ones(len(y), bool)
    fit = np.zeros_like(y)
    for _ in range(rounds):
        used = basis[mask]
        fit = basis @ np.linalg.lstsq(used.T @ used, used.T @ y[mask], rcond=None)[0]
        r = y - fit
        s = 1.4826 * np.median(np.abs(r[mask] - np.median(r[mask])))
        before, mask = mask, np.abs(r) < 3 * s
        if mask.sum() < order + 2 or np.array_equal(mask, before):
            break
    return fit


def _p(dic: dict, block: str, key: str, default=None):
    v = dic.get(block, {}).get(key, default)
    return v.strip("<>") if isinstance(v, str) else v


def experiments(folder: Path) -> list[Path]:
    """Alle 1D- und 2D-Experimente unter ``folder`` (Experimentordner oder Probenordner mit Nummern)."""
    folder = Path(folder)
    if folder.name.isdigit() and (folder / "procs").is_file():  # pdata/1 gewählt
        folder = folder.parent.parent
    if (folder / "acqus").is_file():
        return [folder] if not (folder / "acqu3s").exists() else []
    acqus = list(folder.glob("*/acqus")) or list(folder.glob("*/*/acqus"))  # sonst Datenordner mit mehreren Proben
    found = [p.parent for p in acqus if not (p.parent / "acqu3s").exists()]
    return sorted(found, key=lambda p: (p.parent.name, not p.name.isdigit(), int(p.name) if p.name.isdigit() else p.name))


def is_2d(path: Path) -> bool:
    return (Path(path) / "acqu2s").is_file()


WINDOWS = ["keine", "EM", "GM", "SINE", "QSINE", "TRAP"]  # Index = TopSpin-WDW
_PROC_KEYS = ("WDW", "LB", "GB", "SSB", "TM1", "TM2", "SI", "BC_mod", "ABSF1", "ABSF2", "ABSG", "PSIGN", "NOISF1", "NOISF2")


def dc_correct(fid: np.ndarray, bc_mod: int) -> np.ndarray:
    """FID-Offset wie TopSpin BC_mod, geschätzt aus dem letzten Viertel der FID (dort nur Rauschen):
    1 = single (ein Offset für Real- und Imaginärteil), 2 = quad (je eigener Offset).
    shortcut: spol/qpol/sfil/qfil (3–6) werden nicht korrigiert; nachrüsten, wenn Daten damit auftauchen."""
    tail = fid[-max(len(fid) // 4, 1):]
    if bc_mod == 1:
        o = (tail.real.mean() + tail.imag.mean()) / 2
        return fid - (o + 1j * o)
    if bc_mod == 2:
        return fid - tail.mean()
    return fid


def parameters(path: Path) -> list[tuple[str, str, str]]:
    """Alle Parameter eines Experiments wie TopSpins Parameteransicht: ``(Datei, Name, Wert)`` aus acqus, acqu2s,
    pdata/1/procs und proc2s. Von Listen (P, D, PLW, …) werden die Werte ≠ 0 als „[i]=v“ gezeigt."""
    import nmrglue as ng
    path = Path(path)
    rows = []
    for f in ("acqus", "acqu2s", "pdata/1/procs", "pdata/1/proc2s"):
        if not (path / f).is_file():
            continue
        for k, v in sorted(ng.bruker.read_jcamp(str(path / f)).items()):
            if k.startswith("_"):  # Kommentare/Kopf von nmrglue
                continue
            if isinstance(v, list):
                v = "  ".join(f"[{i}]={str(x).strip('<>')}" for i, x in enumerate(v)
                              if str(x).strip("<> ") not in ("", "0", "0.0")) or "–"
            rows.append((Path(f).name, k, str(v).strip("<>")))
    return rows


def read_proc(path: Path) -> dict:
    """Fenster- und Größenparameter aus pdata/1/procs (leer, wenn es keine gibt)."""
    import nmrglue as ng
    f = Path(path) / "pdata" / "1" / "procs"
    if not f.is_file():
        return {}
    pr = ng.bruker.read_jcamp(str(f))
    return {k: float(pr[k]) for k in _PROC_KEYS if k in pr}


def apodize(data: np.ndarray, proc: dict, sw: float) -> np.ndarray:
    """Fensterfunktion wie TopSpin (WDW 0–5), t = n/SW, AQ = Länge der FID.
    EM: exp(-π·LB·t); GM: exp(-a·t - b·t²) mit a = π·LB, b = -a/(2·GB·AQ) (Maximum bei GB·AQ);
    SINE/QSINE: sin((π-φ)·t/AQ + φ) mit φ = π/SSB (SSB < 2: φ = 0), QSINE quadriert;
    TRAP: Rampe 0→1 bis TM1·AQ, 1 bis TM2·AQ, dann →0."""
    wdw = int(proc.get("WDW", 1))
    lb, gb, ssb = (float(proc.get(k, 0)) for k in ("LB", "GB", "SSB"))
    x = np.arange(len(data)) / len(data)  # t/AQ
    aq = len(data) / sw
    if wdw == 0:
        return data
    if wdw == 1:
        w = np.exp(-np.pi * lb * x * aq)
    elif wdw == 2:
        if lb >= 0:
            raise ValueError("GM: LB muss kleiner als 0 sein")
        if not 0 < gb < 1:
            raise ValueError("GM: GB muss zwischen 0 und 1 liegen")
        a = np.pi * lb
        w = np.exp(-a * x * aq + a / (2 * gb * aq) * (x * aq) ** 2)
    elif wdw in (3, 4):
        phi = np.pi / ssb if ssb >= 2 else 0.0
        w = np.sin((np.pi - phi) * x + phi) ** (wdw - 2)
    elif wdw == 5:
        tm1, tm2 = float(proc.get("TM1", 0)), float(proc.get("TM2", 0))
        if not 0 <= tm1 <= tm2 <= 1:
            raise ValueError("TRAP: es muss 0 ≤ TM1 ≤ TM2 ≤ 1 gelten")
        up = x / tm1 if tm1 else np.ones_like(x)
        down = (1 - x) / (1 - tm2) if tm2 < 1 else np.ones_like(x)
        w = np.clip(np.minimum(up, down), 0, 1)
    else:
        raise ValueError(f"Fensterfunktion WDW = {wdw} wird nicht unterstützt")
    return data * w / max(float(w.max()), 1e-12)  # GM steigt erst an: auf 1 normieren


def load(path: Path, from_fid: bool = False, lb: float | None = None, proc: dict | None = None,
         phase: bool = True) -> Spectrum:
    """Lädt ein Experiment: verarbeitetes Spektrum aus pdata/1, sonst (oder auf Wunsch) aus der FID.
    Die FID wird mit den Fensterparametern aus ``proc`` verarbeitet (Vorgabe: pdata/1/procs wie in TopSpin);
    ``lb`` überschreibt LB. ``phase=False``: nicht phasen, der Aufrufer setzt die Phase selbst (Sitzung)."""
    import nmrglue as ng
    path = Path(path)
    if _kind(path):  # JEOL, Varian oder NMRPipe statt Bruker
        return _load_foreign(path, lb, proc or {}, phase)
    pdata = path / "pdata" / "1"
    acq = ng.bruker.read_acqus_file(str(path))
    proc = {**read_proc(path), **(proc or {})}
    title = (pdata / "title").read_text(errors="replace").strip() if (pdata / "title").is_file() else ""
    meta = dict(
        path=path,
        nucleus=_p(acq, "acqus", "NUC1", "1H"),
        solvent=_p(acq, "acqus", "SOLVENT"),
        pulprog=_p(acq, "acqus", "PULPROG", ""),
        title=title,
    )
    if not from_fid and (pdata / "1r").is_file():
        dic, data = ng.bruker.read_pdata(str(pdata), all_components=(pdata / "1i").is_file())
        if isinstance(data, list):
            cdata = data[0] + 1j * data[1]
        else:
            cdata = data.astype(complex)
        pr = dic["procs"]
        n = len(cdata)
        ppm = pr["OFFSET"] - np.arange(n) * pr["SW_p"] / pr["SF"] / n
        return Spectrum(complex_data=cdata, ppm=ppm, mhz=float(pr["SF"]), from_fid=False, proc=proc, **meta)
    if not (path / "fid").is_file():
        raise FileNotFoundError(f"Weder pdata/1/1r noch fid in {path}")
    dic, data = ng.bruker.read(str(path))
    data = dc_correct(data, int(proc.get("BC_mod", 0)))  # vor dem Filter: das FID-Ende ist dort reines Rauschen
    data = ng.bruker.remove_digital_filter(dic, data)
    data, proc, lb = _transform(data, float(_p(dic, "acqus", "SW_h", 1.0)), meta["nucleus"], proc, lb)
    ppm = np.asarray(bruker.ppm_scale(dic, len(data)), dtype=np.float64)
    return _phased(Spectrum(complex_data=data, ppm=ppm, mhz=float(_p(dic, "acqus", "SFO1", 0.0)), from_fid=True,
                            lb=lb, proc=proc, **meta), phase)


def _transform(fid: np.ndarray, sw: float, nucleus: str, proc: dict, lb: float | None, flip: bool = True):
    """Fensterfunktion, Zero-Filling und Fourier-Transformation einer FID (für alle Hersteller gleich).
    ``flip``: höchste ppm links (Bruker, JEOL, NMRPipe); Varian-Rohdaten liegen schon so. Gibt (Spektrum, proc, lb)."""
    import nmrglue as ng
    if lb is None:
        lb = proc.get("LB", 0.3 if nucleus == "1H" else 1.0)
    proc = {**proc, "LB": float(lb)}
    fid = apodize(fid, proc, sw)
    size = int(proc.get("SI", 0)) or 2 * len(fid)  # SI aus procs, sonst einmal Zero-Filling
    size = min(1 << int(np.ceil(np.log2(max(size, 2)))), 1 << 18)
    data = ng.proc_base.fft(ng.proc_base.zf_size(fid[:size], size))  # SI < TD: FID abschneiden wie TopSpin
    return (data[::-1] if flip else data), proc, lb


def _phased(spec: Spectrum, phase: bool = True) -> Spectrum:
    if not phase:
        return spec
    # Eine in TopSpin eingestellte Phase ist verlässlicher als die automatische: ACME liefert bei ¹H mit großer
    # Dynamik teils dispersive Linien (gegen echte Datensätze geprüft).
    if not spec.use_topspin_phase():
        spec.autophase()
    spec.baseline = True
    spec.update()
    return spec


# ---------------------------------------------------------------- JEOL, Varian/Agilent, NMRPipe (1D)

_PIPE_SUFFIXES = (".fid", ".ft", ".ft1", ".ft2")  # .ft2 nur, um 2D klar abzulehnen
_NUCLEI = {"Proton": "1H", "Carbon13": "13C", "Fluorine19": "19F", "Phosphorus31": "31P", "Nitrogen15": "15N",
           "Silicon29": "29Si", "Deuterium": "2H", "Lithium7": "7Li", "Boron11": "11B", "Sodium23": "23Na"}


def _is_pipe_head(head: bytes) -> bool:
    """NMRPipe-Kopf: Float Nr. 3 (Byte 8) ist 2,345, je nach Byteordnung der Datei."""
    import struct
    return len(head) >= 12 and any(abs(struct.unpack(f"{o}3f", head[:12])[2] - 2.345) < 1e-3 for o in "<>")


def _kind(path: Path) -> str | None:
    """Herstellerformat einer 1D-/2D-Datei oder eines Ordners: ``jeol``, ``varian``, ``pipe`` oder None.
    Liest höchstens 16 Byte und wirft nie eine Ausnahme."""
    try:
        path = Path(path)
        if path.is_dir():
            return "varian" if (path / "fid").is_file() and (path / "procpar").is_file() else None
        if not path.is_file():
            return None
        if path.name in ("fid", "procpar"):
            return "varian" if _kind(path.parent) else None
        suffix = path.suffix.lower()
        if suffix not in (".jdf",) + _PIPE_SUFFIXES:
            return None
        with path.open("rb") as f:
            head = f.read(16)
        if suffix == ".jdf":
            return "jeol" if head.startswith(b"JEOL.NMR") else None
        return "pipe" if _is_pipe_head(head) else None
    except Exception:
        return None


def sniff(path: Path) -> bool:
    """True für JEOL-Delta-Dateien (``.jdf``, Magic ``JEOL.NMR``), Varian-/Agilent-Ordner (``fid`` + ``procpar``,
    auch die beiden Dateien selbst) und NMRPipe-Dateien (``.fid``, ``.ft``, ``.ft1``, ``.ft2``). Bruker und JCAMP: siehe
    ``experiments`` und ``is_nmr_jcamp``."""
    return _kind(path) is not None


def _nucleus(name: str) -> str:
    """Kernname im Bruker-Stil (``1H``, ``13C``) aus ``Proton``, ``Carbon13``, ``H1``, ``C13`` oder ``13C``."""
    import re
    name = (name or "").strip()
    if name in _NUCLEI:
        return _NUCLEI[name]
    m = re.fullmatch(r"([A-Za-z]{1,2})(\d+)", name)
    return m.group(2) + m.group(1) if m else name or "1H"


def _axis(centre: float, sw: float, obs: float, n: int) -> np.ndarray:
    """ppm-Achse wie bei Bruker: links die höchste ppm, Mitte bei ``centre`` (ppm), Breite ``sw`` (Hz)."""
    return centre + (sw / 2 - np.arange(n) * sw / n) / obs


def _load_foreign(path: Path, lb: float | None, proc: dict, phase: bool = True) -> Spectrum:
    import nmrglue as ng
    kind = _kind(path)
    if kind == "varian":
        folder = path if path.is_dir() else path.parent
        dic, data = ng.varian.read(str(folder))
        if data.ndim != 1:
            raise ValueError(f"{folder.name}: Varian-Daten mit mehreren Dimensionen oder Arrays werden nicht gelesen")
        pp = dic["procpar"]

        def par(key: str, default=None):
            v = pp.get(key, {}).get("values")
            return v[0] if v else default

        sw, obs = float(par("sw")), float(par("sfrq"))
        ref = float(par("reffrq", obs))  # Frequenz von 0 ppm in MHz
        # rfl/rfp: Die Referenzlinie liegt rfl Hz vom rechten Rand und hat die Frequenz rfp (Hz, bezogen auf reffrq)
        centre = (float(par("rfp", 0)) - float(par("rfl", sw / 2)) + sw / 2) / ref
        meta = dict(path=folder, nucleus=_nucleus(par("tn", "H1")), solvent=par("solvent") or None,
                    pulprog=par("pslabel", ""), title=str(par("samplename", "") or par("comment", "")).strip(),
                    mhz=obs)
        flip = False  # shortcut: Orientierung nur aus der nmrglue-Konvention, nicht an echten Varian-Daten geprüft
        # shortcut: lsfid/phfid und die Filterrampe der DDR-Empfänger werden nicht entfernt; die Phase fängt das auf
    elif kind == "jeol":
        dic, data = ng.jeol.read(str(path))
        head, pp = dic["header"], dic["parameters"]
        if head["data_dimension_number"] != 1:
            raise ValueError(f"{path.name}: 2D-Spektren im JEOL-Format werden nicht gelesen")
        if head["units"][0][2] != "second":
            raise ValueError(f"{path.name}: JEOL-Datei ist schon transformiert; nur FIDs werden gelesen")
        a = np.abs(data[:64])
        data = data[int(np.argmax(a > 0.2 * a.max())):]  # Gruppenverzögerung: der Empfänger-Filter lässt die FID verspätet beginnen
        # shortcut: Gruppenverzögerung als ganze Punkte am Einsatz der FID geschätzt, den Rest gleicht die Phase aus
        sw, obs, centre = float(pp["x_sweep"]), float(pp["x_freq"]) / 1e6, float(pp["x_offset"])
        meta = dict(path=path, nucleus=_nucleus(pp["x_domain"]), solvent=str(pp.get("solvent") or "") or None,
                    pulprog="", title=head.get("title", "").strip(), mhz=obs)
        flip = True
    else:  # pipe
        dic, data = ng.pipe.read(str(path))
        if data.ndim != 1:
            raise ValueError(f"{path.name}: NMRPipe-Daten mit mehreren Dimensionen werden nicht gelesen")
        sw, obs, centre = dic["FDF2SW"], dic["FDF2OBS"], dic["FDF2CAR"]
        meta = dict(path=path, nucleus=_nucleus(str(dic.get("FDF2LABEL", ""))), solvent=None, pulprog="",
                    title="", mhz=float(obs))
        flip = True
        if dic["FDF2FTFLAG"]:  # schon transformiert: nur anzeigen (links die höchste ppm, wie NMRPipe es ablegt)
            data = np.asarray(data).astype(complex)
            return Spectrum(complex_data=data, ppm=_axis(centre, sw, obs, len(data)), from_fid=False, proc=proc,
                            **meta)
    data, proc, lb = _transform(np.asarray(data).astype(complex), float(sw), meta["nucleus"], proc, lb, flip)
    return _phased(Spectrum(complex_data=data, ppm=_axis(centre, float(sw), meta["mhz"], len(data)), from_fid=True,
                            lb=lb, proc=proc, **meta), phase)


def reference_to_solvent(spec: Spectrum, tol: float | None = None) -> float | None:
    """Größten Peak nahe dem Restsignal des Lösungsmittels auf seinen Literaturwert setzen."""
    key = solvent_key(spec.solvent)
    if key is None or not SOLVENTS[key].get(spec.nucleus) or spec.pulprog.lower().startswith(("dept", "apt", "jmod")):
        return None  # DEPT/APT zeigen das deuterierte Lösungsmittel nicht
    target = SOLVENTS[key][spec.nucleus][0]
    old = _solvent_centre(spec, target, tol)
    if old is None:
        return None
    spec.shift_reference(old, target)
    return target - old


def _solvent_centre(spec: Spectrum, target: float, tol: float | None = None) -> float | None:
    """Gemessene Mitte des Lösungsmittelsignals nahe ``target`` (auch bei noch nicht referenziertem Spektrum)."""
    tol = tol or (0.15 if spec.nucleus == "1H" else 1.5)
    near = pick_peaks(spec, target - tol, target + tol, snr=10, min_rel=0.3)
    if not near:
        return None
    anchor = min(near, key=lambda p: abs(p.ppm - target))  # nächster deutlicher Peak, nicht der größte
    # Mitte des Lösungsmittel-Multipletts (CDCl3-Triplett, DMSO-Septett …), nicht eine Außenlinie
    span = 0.6 if spec.nucleus != "1H" else 0.005
    group = [p for p in near if abs(p.ppm - anchor.ppm) <= span and p.height > 0.3 * anchor.height]
    return float(np.average([p.ppm for p in group], weights=[p.height for p in group]))


# ---------------------------------------------------------------- Peaks und Integrale


@dataclass
class Peak:
    ppm: float
    height: float


def topspin_phase(path: Path) -> tuple[float, float] | None:
    """(PHC0, PHC1) aus pdata/1/procs, wenn dort gephast wurde; sonst None. Nur bei Geräten mit GRPDLY in acqus: bei
    älteren (DSPFVS < 14, Filterkorrektur aus Tabelle) passt die TopSpin-Phase nicht zur hiesigen Transformation."""
    import nmrglue as ng
    f, acq = Path(path) / "pdata" / "1" / "procs", Path(path) / "acqus"
    if not f.is_file() or not acq.is_file() or float(ng.bruker.read_jcamp(str(acq)).get("GRPDLY", -1)) <= 0:
        return None
    pr = ng.bruker.read_jcamp(str(f))
    p0, p1 = float(pr.get("PHC0", 0)), float(pr.get("PHC1", 0))
    return (p0, p1) if p0 or p1 else None


def jmod_sign(spec: Spectrum) -> int | None:
    """Bei J-modulierten Spektren (jmod, APT) das Vorzeichen der Klasse C/CH2: Die Richtung hängt von der Phase ab,
    das deuterierte Lösungsmittel (keine ¹H-Kopplung) zeigt aber immer in dieselbe Richtung wie quartäre C.
    None, wenn kein jmod/APT, kein 13C oder kein Lösungsmittelsignal erkennbar ist."""
    key = solvent_key(spec.solvent)
    if spec.nucleus != "13C" or not spec.pulprog.lower().startswith(("jmod", "apt")) or key is None \
            or not SOLVENTS[key].get("13C"):
        return None
    target = SOLVENTS[key]["13C"][0]
    y = spec.real[spec.window(target - 1.5, target + 1.5)]
    if not len(y):
        return None
    v = float(y[np.argmax(np.abs(y))])
    return int(np.sign(v)) if abs(v) > 8 * spec.noise() else None


PEAK_SIGNS = ["positiv", "negativ", "beide"]  # Index = TopSpin-PSIGN


def default_psign(spec: Spectrum) -> int:
    """PSIGN aus procs; DEPT/APT/JMOD haben negative Signale, dort ohne Vorgabe beide."""
    if "PSIGN" in spec.proc and spec.proc["PSIGN"]:
        return int(spec.proc["PSIGN"])
    return 2 if spec.pulprog.lower().startswith(EDITED) else 0


def pick_peaks(spec: Spectrum, lo: float | None = None, hi: float | None = None, snr: float = 8.0,
               min_rel: float = 0.0, psign: int = 0) -> list[Peak]:
    """Peaks über ``snr``·Rauschen (und über ``min_rel``·größter Peak im Bereich).
    ``psign`` wie TopSpin: 0 positive, 1 negative (Höhe < 0), 2 beide Vorzeichen."""
    from scipy.signal import find_peaks
    sl = spec.window(lo, hi) if lo is not None and hi is not None else slice(0, len(spec.real))
    y = spec.real[sl]
    signs = {0: (1,), 1: (-1,), 2: (1, -1)}[psign]
    top = max(float((s * y).max(initial=0)) for s in signs)
    thr = max(snr * spec.noise(), min_rel * top)
    out = []
    for s in signs:
        idx, _ = find_peaks(s * y, height=thr, prominence=thr / 2)
        out += [Peak(_interp(spec.ppm[sl], s * y, i), float(y[i])) for i in idx]
    return sorted(out, key=lambda p: -p.ppm)


# halbe Breite des 13C-Lösungsmittelmultipletts in Hz (Kopplung zu Deuterium · Zahl der D); sonst Septett CD3
_CD_SPREAD = {"cdcl3": 32.0, "c6d6": 24.0, "cd2cl2": 54.0, "d2o": 0.0}


def drop_solvent(spec: Spectrum, peaks: list[Peak]) -> list[Peak]:
    """Peaks von Restlösungsmittel (samt 13C-Multiplett), Wasser (1H) und TMS (0 ppm) entfernen, wie TopSpins
    Lösungsmittelfilter beim Peakpicking. Toleranz: 0.02 ppm (1H) bzw. 0.1 ppm (13C) für die Referenzierung.
    shortcut: feste Lagen nach Fulmer 2010, kein Mustervergleich; ein echtes Signal genau dort fällt mit heraus."""
    key = solvent_key(spec.solvent)
    table = SOLVENTS[key] if key else {}
    if spec.nucleus == "1H":
        spots, tol = [0.0] + table.get("1H", []) + table.get("water", []), 0.02
    else:
        spots, tol = [0.0] + table.get(spec.nucleus, []), 0.1
    spread = _CD_SPREAD.get(key, 63.0) / spec.mhz if spec.nucleus == "13C" and key else 0.0
    # noch nicht referenziert: alle Lagen um den gemessenen Versatz des Lösungsmittelsignals verschieben
    main = table.get(spec.nucleus, [])
    seen = _solvent_centre(spec, main[0]) if main else None
    off = seen - main[0] if seen is not None else 0.0
    return [p for p in peaks
            if not any(abs(p.ppm - x - off) <= tol + (spread if x else 0.0) for x in spots)]


def read_peaklist(path: Path) -> list[Peak]:
    """Peaks aus TopSpins peaklist.xml (Datei oder Experimentordner → pdata/1/peaklist.xml); leer, wenn keine.
    Messdateien (JEOL, JCAMP) haben keine; eine beschädigte Liste gibt ``ValueError``."""
    path = Path(path)
    f = path if path.suffix.lower() == ".xml" else path / "pdata" / "1" / "peaklist.xml"
    if not f.is_file():
        return []
    try:
        root = ET.parse(f).getroot()
        peaks = [Peak(float(e.get("F1")), float(e.get("intensity", 0))) for e in root.iter("Peak1D") if e.get("F1")]
    except (ET.ParseError, ValueError) as e:
        raise ValueError(f"TopSpin-Peakliste nicht lesbar (beschädigt?): {f}") from e
    return sorted(peaks, key=lambda p: -p.ppm)


def write_peaklist(spec: Spectrum, peaks: list[Peak], path: Path) -> None:
    """Peakliste im TopSpin-Format (PeakList/PeakList1D/Peak1D F1, intensity, type=0)."""
    p = spec.path
    root = ET.Element("PeakList")
    lst = ET.SubElement(root, "PeakList1D")
    ET.SubElement(lst, "PeakList1DHeader", creator="Peakwerk", date=str(datetime.datetime.now()),
                  expNo=p.name if p.name.isdigit() else "1", name=p.parent.name, owner="", procNo="1",
                  source=str(p.parent.parent))
    for pk in sorted(peaks, key=lambda q: -q.ppm):
        ET.SubElement(lst, "Peak1D", F1=f"{pk.ppm:.4f}", intensity=f"{pk.height:f}", type="0")
    ET.indent(root, space="  ")
    ET.ElementTree(root).write(path, encoding="UTF-8", xml_declaration=True)


def _interp(x: np.ndarray, y: np.ndarray, i: int) -> float:
    """Peaklage zwischen den Datenpunkten (Parabel durch drei Punkte)."""
    if 0 < i < len(y) - 1:
        a, b, c = y[i - 1], y[i], y[i + 1]
        d = a - 2 * b + c
        off = 0.5 * (a - c) / d if d else 0.0
        return float(x[i] + off * (x[i + 1] - x[i]))
    return float(x[i])


@dataclass
class Line:
    """Eine angepasste Linie (Pseudo-Voigt): Lage, Höhe, Halbwertsbreite (Hz), Lorentz-Anteil η, Fläche."""

    ppm: float
    height: float
    fwhm_hz: float
    eta: float
    area: float  # in derselben Einheit wie integrate() (Summe über Datenpunkte)


def _pvoigt(x: np.ndarray, x0: float, h: float, w: float, eta: float) -> np.ndarray:
    u = ((x - x0) / w) ** 2  # w = halbe Halbwertsbreite
    return h * (eta / (1 + u) + (1 - eta) * np.exp(-np.log(2) * u))


def deconvolve(spec: Spectrum, lo: float, hi: float, max_lines: int = 12) -> tuple[list[Line], np.ndarray]:
    """Linienzerlegung wie TopSpin dcon: Summe von Pseudo-Voigt-Linien (Lorentz/Gauß gemischt) plus konstanter
    Untergrund, an das Spektrum zwischen lo und hi angepasst (kleinste Quadrate). Startwerte: die Peaks im Bereich.
    Gibt die Linien und die angepasste Kurve (auf spec.ppm[window]) zurück."""
    from scipy.optimize import least_squares
    sl = spec.window(lo, hi)
    hz = spec.ppm[sl] * spec.mhz
    y = spec.real[sl]
    peaks = sorted(pick_peaks(spec, lo, hi, snr=5, min_rel=0.02), key=lambda p: -p.height)[:max_lines]
    if not peaks:
        return [], np.zeros_like(y)
    step = spec.hz_per_point
    w0 = max(2 * step, 0.5)
    x0 = [v for p in peaks for v in (p.ppm * spec.mhz, p.height, w0, 0.5)] + [0.0]
    lb = [v for p in peaks for v in (p.ppm * spec.mhz - 5 * w0, 0, 0.5 * step, 0)] + [-np.inf]
    ub = [v for p in peaks for v in (p.ppm * spec.mhz + 5 * w0, 10 * p.height, 50 * w0, 1)] + [np.inf]

    def model(q: np.ndarray) -> np.ndarray:
        return q[-1] + sum(_pvoigt(hz, *q[4 * k:4 * k + 4]) for k in range(len(peaks)))

    q = least_squares(lambda q: model(q) - y, x0, bounds=(lb, ub)).x
    lines = []
    for k in range(len(peaks)):
        c, h, w, eta = q[4 * k:4 * k + 4]
        area_hz = h * w * (eta * np.pi + (1 - eta) * np.sqrt(np.pi / np.log(2)))
        lines.append(Line(float(c / spec.mhz), float(h), float(2 * w), float(eta), float(area_hz / step)))
    return sorted(lines, key=lambda l: -l.ppm), model(q)


def _detrended_std(y: np.ndarray) -> float:
    x = np.arange(len(y))
    return float(np.std(y - np.polyval(np.polyfit(x, y, 1), x), ddof=1))


def sino(spec: Spectrum, lo: float, hi: float) -> tuple[float, float, float]:
    """Signal/Rauschen wie TopSpin sino: größtes Signal zwischen lo und hi geteilt durch 2·Rauschen. Rauschen =
    Standardabweichung im Rauschbereich nach Abzug eines linearen Trends. Rauschbereich: NOISF1–NOISF2 aus procs,
    sonst das ruhigste 1/64 des Spektrums ohne das stärkste Signal. Gibt (S/N, Rauschbereich lo, hi) zurück."""
    sl = spec.window(lo, hi)
    sig = spec.real[sl]
    top = sl.start + int(np.argmax(sig))
    p = spec.proc
    if p.get("NOISF1", 0) != p.get("NOISF2", 0):
        nl, nh = sorted((p["NOISF1"], p["NOISF2"]))
    else:
        a, b = _quiet_window(spec.real, top)
        nl, nh = sorted((float(spec.ppm[a]), float(spec.ppm[b])))
    noise = _detrended_std(spec.real[spec.window(nl, nh)])
    return float(sig.max()) / (2 * noise) if noise else float("inf"), nl, nh


def _quiet_window(real: np.ndarray, top: int) -> tuple[int, int] | None:
    """Ruhigstes Fenster (1/64 des Spektrums, halb überlappend) als Indizes (a, b), nicht am Signal ``top``."""
    n = len(real)
    w = max(n // 64, 16)
    best = None
    for a in range(0, n - w + 1, w // 2):
        b = a + w - 1
        if a - w <= top <= b + w:
            continue  # nicht am gemessenen Signal
        s = _detrended_std(real[a:b + 1])
        if best is None or s < best[0]:
            best = (s, a, b)
    return best[1:] if best else None


def read_intrng(path: Path, mhz: float | None = None) -> list[tuple[float, float]]:
    """Integralbereiche (lo, hi in ppm) aus TopSpins pdata/1/intrng; leer, wenn es keine gibt.
    Kopfzeile „P …“ oder „A …“: ppm. Kopfzeile „H …“: Hz auf der Achse des Spektrums, ppm = Hz / SF; SF aus ``mhz``
    oder aus der Datei ``procs`` neben intrng (Schlüssel ##$SF=). Ohne SF (oder SF ≤ 0) bleibt die Liste leer
    statt zu raten. Unbekannte Kopfzeile: leer.
    shortcut: Hz-Format nur aus der Beschreibung bekannt, Einheit nach der Kopfzeile ohne Skalierungsfaktor;
    mit echter Hz-Gerätedatei prüfen."""
    path = Path(path)
    f = path if path.is_file() else path / "pdata" / "1" / "intrng"
    if not f.is_file():
        return []
    lines = f.read_text(errors="replace").split("\n")
    kind = lines[0][:1] if lines else ""
    if kind not in ("P", "A", "H"):
        return []
    scale = 1.0
    if kind == "H":
        if mhz is None:
            m = re.search(r"##\$SF=\s*([-+0-9.eE]+)", (f.parent / "procs").read_text(errors="replace")
                          if (f.parent / "procs").is_file() else "")
            mhz = float(m.group(1)) if m else None
        if not mhz or mhz <= 0:
            return []
        scale = 1 / mhz
    out = []
    for line in lines[1:]:
        try:
            a, b = (float(x) * scale for x in line.split()[:2])
        except ValueError:
            continue  # Leer- oder Zusatzzeilen
        out.append((min(a, b), max(a, b)))
    return sorted(out, key=lambda r: -r[1])


def write_intrng(regions: list[tuple[float, float]], path: Path) -> None:
    """Integralbereiche im TopSpin-Format intrng: Kopfzeile „P 0“ (ppm), dann je Bereich „hoch  tief“."""
    rows = sorted(((max(a, b), min(a, b)) for a, b in regions), reverse=True)
    Path(path).write_text("P 0\n" + "".join(f"{hi:.6f}   {lo:.6f}\n" for hi, lo in rows))


def series_table(specs: list[Spectrum], regions: list[tuple[float, float]]) -> list[list[float]]:
    """Integrale derselben Bereiche in mehreren Spektren, je Spektrum relativ zum ersten Bereich (= 1), damit
    Konzentration und Scanzahl herausfallen – z. B. Umsatz bei der Reaktionsverfolgung."""
    out = []
    for s in specs:
        raw = [integrate(s, lo, hi) for lo, hi in regions]
        out.append([r / raw[0] if raw[0] else float("nan") for r in raw])
    return out


def integrate(spec: Spectrum, a: float, b: float) -> float:
    sl = spec.window(a, b)
    return float(np.sum(spec.real[sl]))  # Punktabstand ist konstant: Summe reicht für relative Integrale



def qnmr_content(i_a: float, n_a: float, mw_a: float, w_a: float,
                 i_s: float, n_s: float, mw_s: float, w_s: float, p_s: float = 100.0) -> float:
    """Gehalt des Analyten in % (qNMR, interner Standard):
    P_a = (I_a/I_s) · (N_s/N_a) · (M_a/M_s) · (m_s/m_a) · P_s
    I Integral, N Zahl der H im Signal, M Molmasse (g/mol), m Einwaage, P Reinheit des Standards (%)."""
    if min(n_a, mw_a, w_a, n_s, mw_s, w_s) <= 0 or i_s == 0:
        raise ValueError("H-Zahlen, Molmassen, Einwaagen und das Standard-Integral müssen größer als 0 sein")
    return i_a / i_s * n_s / n_a * mw_a / mw_s * w_s / w_a * p_s

# ---------------------------------------------------------------- Multipletts


@dataclass
class Multiplet:
    lo: float
    hi: float
    center: float
    kind: str  # s, d, t, dd, dt, …, m
    js: list[float]  # Kopplungskonstanten in Hz, absteigend
    integral: float = 0.0
    nh: float | None = None
    manual: bool = False  # Grenzen von Hand gesetzt: bleiben beim erneuten Auswerten erhalten

    def text(self) -> str:
        n = ""
        if self.nh is not None and round(self.nh):  # ganze H, nie „0H“; krumme Werte meldet ``nh_hint``
            n = f", {self.nh:.0f}H"
        if self.kind == "m":
            return f"{self.hi:.2f} – {self.lo:.2f} (m{n})"
        j = ""
        if self.js:
            j = ", J = " + ", ".join(f"{v:.1f}" for v in self.js) + " Hz"
        return f"{self.center:.2f} ({self.kind}{j}{n})"


_NAMES = {1: "d", 2: "t", 3: "q", 4: "p", 5: "sext", 6: "sept", 7: "oct", 8: "non"}


def analyse_multiplet(spec: Spectrum, a: float, b: float) -> Multiplet:
    """Multiplett 1. Ordnung im Bereich a–b: Linien schrittweise um die jeweils kleinste
    Kopplung zurückfalten (J-Baum). Lässt sich das Muster nicht erklären, ist es ein „m“."""
    lo, hi = sorted((a, b))
    sol = [c for c in solvent_lines(spec) if lo < c < hi] if spec.nucleus == "1H" and hi - lo >= 0.05 else []
    # Lösungsmittellinie im Bereich (CHCl3 neben einem Aromaten-d) gehört nicht zum Muster
    rel = 0.04
    if sol:  # Schwelle relativ zur größten Linie der Probe, nicht zur (oft riesigen) Lösungsmittellinie
        every = pick_peaks(spec, lo, hi, snr=5)
        own = [p.height for p in every if all(abs(p.ppm - c) * spec.mhz > 1.5 for c in sol)]
        rel = 0.04 * max(own, default=0) / max((p.height for p in every), default=1)
    peaks = [p for p in pick_peaks(spec, lo, hi, snr=5, min_rel=rel) if all(abs(p.ppm - c) * spec.mhz > 1.5 for c in sol)]
    integ = signal_integral(spec, lo, hi)
    if not peaks:
        return Multiplet(lo, hi, (lo + hi) / 2, "m", [], integ)
    hz = np.array([p.ppm for p in peaks]) * spec.mhz
    lines, tol = sorted(zip(hz, [p.height for p in peaks])), max(0.6, 2.5 * spec.hz_per_point)
    # zweiter Versuch mit mehr Spielraum: Linienüberlappung macht aus 1:3:3:1 schnell 1:2.8:2.8:1
    js = _jtree(lines, tol)
    if js is None:
        js = _jtree(lines, tol, rest=0.35)
    strong = [l for l in lines if l[1] >= 0.1 * max(h for _, h in lines)]
    if js is None and 1 < len(strong) < len(lines):  # schwache Fremdlinie (Fett, Satellit) im Bereich weglassen
        lines, hz = strong, np.array([x for x, _ in strong])
        js = _jtree(lines, tol) or _jtree(lines, tol, rest=0.35)
    if js is None or max(js, default=0) > 22:  # über ~20 Hz koppeln H praktisch nie: zwei getrennte Signale
        return Multiplet(lo, hi, float(np.average([x for x, _ in lines], weights=[h for _, h in lines])) / spec.mhz,
                         "m", [], integ)
    center = float(np.mean(hz[[0, -1]])) / spec.mhz
    # gleiche Kopplungen zusammenfassen, Benennung von der größten zur kleinsten (dt = d groß, t klein)
    groups: list[list[float]] = []
    for j in sorted(js, reverse=True):
        if groups and abs(groups[-1][0] - j) < max(0.5, 0.1 * j):
            groups[-1].append(j)
        else:
            groups.append([j])
    if not groups:
        return Multiplet(lo, hi, center, "s", [], integ)
    kind = "".join(_NAMES.get(len(g), "m") for g in groups)
    return Multiplet(lo, hi, center, kind, [round(float(np.mean(g)), 1) for g in groups], integ)


_SPINS = {v: k for k, v in _NAMES.items()}


def stick_lines(m: Multiplet) -> list[tuple[float, float]]:
    """Linien (Hz relativ zur Mitte, relative Intensität, Summe 1) eines Multipletts 1. Ordnung: je Kopplung
    n gleichwertige Spins → Binomialaufspaltung. Leer bei „m“ oder wenn Typ und J-Zahl nicht zusammenpassen."""
    if m.kind == "s":
        return [(0.0, 1.0)]
    names = re.findall(r"sext|sept|oct|non|[dtqp]", m.kind)
    if m.kind == "m" or "".join(names) != m.kind or len(names) != len(m.js):
        return []
    lines = {0.0: 1.0}
    for name, j in zip(names, m.js):
        n = _SPINS[name]
        new: dict[float, float] = {}
        for x, h in lines.items():
            for k in range(n + 1):
                pos = round(x + (k - n / 2) * j, 6)
                new[pos] = new.get(pos, 0.0) + h * math.comb(n, k) / 2 ** n
        lines = new
    return sorted(lines.items())


def simulate(spec: Spectrum, mults: list[Multiplet], fwhm_hz: float | list[float] = 1.0) -> np.ndarray:
    """Spektrum 1. Ordnung (Lorentzlinien) aus den Multipletts auf der ppm-Achse von spec, wie die Simulation
    aus der Multiplett-Tabelle. Fläche je Multiplett = H-Zahl × Integral pro H (sonst sein gemessenes Integral),
    in derselben Einheit wie integrate(); so fallen falsche H-Zahlen und Kopplungen als Abweichung auf.
    shortcut: nur 1. Ordnung (Δν ≫ J), ohne Dacheffekte/AB-Systeme; ``spinsys`` rechnet höhere Ordnung, braucht aber
    die Struktur – hier erst einbauen, wenn die Überlagerung aus der Multiplett-Tabelle das zeigen soll."""
    with_h = [m for m in mults if m.nh]
    unit = sum(m.integral for m in with_h) / sum(m.nh for m in with_h) if with_h else None
    hz = spec.ppm * spec.mhz
    widths = fwhm_hz if isinstance(fwhm_hz, list) else [fwhm_hz] * len(mults)  # eine Breite je Multiplett
    y = np.zeros_like(hz)
    for m, width in zip(mults, widths):
        w = width / 2
        area = m.nh * unit if unit and m.nh else m.integral
        h0 = area * spec.hz_per_point / (np.pi * w)  # Lorentz-Fläche h·π·w, in Datenpunkten gezählt
        for x, rel in stick_lines(m):
            y += h0 * rel / (1 + ((hz - m.center * spec.mhz - x) / w) ** 2)
    return y


def fwhm(spec: Spectrum, ppm: float) -> float:
    """Halbwertsbreite (Hz) des Peaks bei ppm: von der Spitze bis zur halben Höhe nach beiden Seiten, linear
    interpoliert. NaN, wenn eine Seite vorher in ein Nachbarsignal läuft (Tal über der halben Höhe)."""
    return _fwhm(spec.real, spec.ppm, int(np.argmin(np.abs(spec.ppm - ppm))), spec.mhz)


def _fwhm(y: np.ndarray, ppm: np.ndarray, i: int, mhz: float) -> float:
    s = 1.0 if y[i] >= 0 else -1.0
    y = s * y
    half = y[i] / 2
    edges = []
    for step in (-1, 1):
        k, low = i, y[i]
        while 0 <= k + step < len(y) and y[k + step] > half:
            k += step
            low = min(low, y[k])
            if y[k] - low > 0.1 * y[i]:
                return float("nan")  # deutlich wieder ansteigend: überlappender Nachbar, kein Rauschzacken
        if not 0 <= k + step < len(y):
            return float("nan")
        a, b = y[k], y[k + step]
        edges.append(ppm[k] + (ppm[k + step] - ppm[k]) * (a - half) / (a - b))
    return float(abs(edges[1] - edges[0]) * mhz)


def _jtree(lines: list[tuple[float, float]], tol: float, rest: float = 0.2) -> list[float] | None:
    # Multipletts 1. Ordnung sind symmetrisch: Intensitäten spiegeln gleicht den Dacheffekt aus
    hs = [h for _, h in lines]
    lines = [[x, (h + hs[-1 - i]) / 2] for i, (x, h) in enumerate(lines)]
    js: list[float] = []
    while len(lines) > 1:
        if len(js) > 7:
            return None
        j = lines[1][0] - lines[0][0]
        work = [list(l) for l in lines]
        orig = {i: l[1] for i, l in enumerate(work)}
        new: list[list[float]] = []
        alive = list(range(len(work)))
        while alive:
            i = alive.pop(0)
            x, h = work[i]
            new.append([x + j / 2, h])
            k = next((k for k in alive if abs(work[k][0] - (x + j)) < tol), None)
            if k is None:
                return None
            work[k][1] -= h
            if work[k][1] <= rest * orig[k]:  # Rest im Rahmen des Rauschens
                alive.remove(k)
        # zusammenfallende Linien vereinen
        merged: list[list[float]] = []
        for x, h in sorted(new):
            if merged and abs(merged[-1][0] - x) < tol:
                merged[-1][1] += h
            else:
                merged.append([x, h])
        lines = merged
        js.append(j)
    return js


def normalise(mults: list[Multiplet], ref: Multiplet, nh: float) -> None:
    """Integrale so skalieren, dass ``ref`` ``nh`` Protonen entspricht."""
    for m in mults:
        m.nh = round(m.integral / ref.integral * nh, 2) if ref.integral else None


def nh_hint(mults: list[Multiplet]) -> str:
    """Signale, deren Integral um ≥ 0,25 H von einer ganzen Zahl abweicht (im Experimentalteil gerundet); sonst leer."""
    odd = [m for m in mults if m.nh is not None and abs(m.nh - round(m.nh)) >= 0.25]
    if not odd:
        return ""
    return "Integral nicht ganzzahlig, bitte prüfen: " + ", ".join(
        f"δ {m.center:.2f} ({m.nh:.1f} H)" for m in sorted(odd, key=lambda m: -m.center))


def report(spec: Spectrum, mults: list[Multiplet]) -> str:
    """Zeile für den Experimentalteil, z. B. ``1H NMR (500 MHz, CDCl3) δ 7.21 (d, J = 8.1 Hz, 2H), …``."""
    head = f"{_nuc(spec.nucleus)} NMR ({spec.mhz:.0f} MHz, {spec.solvent or '?'}) δ "
    return head + ", ".join(m.text() for m in sorted(mults, key=lambda m: -m.center)) + "."


def _nuc(n: str) -> str:
    return {"1H": "¹H", "13C": "¹³C", "19F": "¹⁹F", "31P": "³¹P", "15N": "¹⁵N", "29Si": "²⁹Si", "77Se": "⁷⁷Se"}.get(n, n)


# ---------------------------------------------------------------- automatische Komplettanalyse


def signal_regions(spec: Spectrum, min_rel: float = 0.015, merge_hz: float = 12.0) -> list[tuple[float, float]]:
    """Signalbereiche (lo, hi): Punkte über der Schwelle, Lücken bis ``merge_hz`` (Abstand der Linien
    eines Multipletts) überbrückt. Lösungsmittelsignal und TMS werden herausgeschnitten (±6 Hz),
    Bereiche, in denen Wasser das stärkste Signal ist, entfallen."""
    y = spec.real
    # Schwelle relativ zum größten Probensignal: ein riesiges CHCl3-Signal (verdünnte Probe) soll kleine
    # Linien der Probe nicht unterdrücken
    every = pick_peaks(spec, snr=10)
    if not every:
        return []
    sol = solvent_lines(spec, every)
    top = max((p.height for p in every if all(abs(p.ppm - c) * spec.mhz > 1.5 for c in sol)),
              default=max(p.height for p in every))
    peaks = [p for p in every if p.height >= min_rel * top]
    thr = max(5 * spec.noise(), 0.002 * top)
    hz = spec.hz_per_point
    key = solvent_key(spec.solvent)
    # Lösungsmittel mitten in einem Signal (CHCl3 in den Aromaten) wird nicht herausgeschnitten, sonst fehlen
    # dem Signal H; signal_integral zieht dort nur die Lösungsmittellinie ab
    near_hz = 15 / spec.mhz
    def height(c: float) -> float:
        return max((p.height for p in every if abs(p.ppm - c) * spec.mhz <= 1.5), default=0.0)

    # TMS/DSS (0 ppm) immer heraus; Nachbarlinien unter 10 % (29Si-/13C-Satelliten) zählen nicht als Probe
    cut = [c for c in sol if abs(c) < 0.05 or not any(
        1.5 / spec.mhz < abs(p.ppm - c) < near_hz and p.height >= 0.1 * height(c) for p in peaks)]
    water = SOLVENTS[key]["water"] if key and spec.nucleus == "1H" else []
    pad = max(1, int(1.5 / hz))  # 1.5 Hz Rand um jede Linie
    runs = _runs(y, thr, max(1, int(merge_hz / hz)))
    # Linien eines Multipletts liegen höchstens ~20 Hz auseinander (größte übliche H,H-Kopplung): Bereiche mit
    # größeren Lücken zwischen Peaks an der tiefsten Stelle teilen, auch wenn ein breiter Fuß sie verbindet
    split_pts = int(20.0 / hz)
    idx = sorted(int(np.argmin(np.abs(spec.ppm - p.ppm))) for p in peaks)
    split: list[list[int]] = []
    for a, b in runs:
        inner = [i for i in idx if a <= i <= b]
        for i, k in zip(inner, inner[1:]):
            if k - i > split_pts:
                cut_at = i + int(np.argmin(y[i:k]))
                split.append([a, cut_at])
                a = cut_at + 1
        split.append([a, b])
    runs = split
    w = 6 / spec.mhz
    out = []
    for a, b in runs:
        a, b = max(0, a - pad), min(len(y) - 1, b + pad)
        parts = [tuple(sorted((float(spec.ppm[a]), float(spec.ppm[b]))))]
        for c in cut:
            parts = [q for lo, hi in parts for q in ((lo, hi),) if not lo < c < hi] + \
                    [q for lo, hi in parts if lo < c < hi for q in ((lo, c - w), (c + w, hi)) if q[1] > q[0]]
        for lo, hi in parts:
            inside = [p for p in peaks if lo <= p.ppm <= hi]
            if not inside:
                continue  # Rauschen oder Fuß eines anderen Signals
            tallest = max(inside, key=lambda p: p.height).ppm
            if any(abs(tallest - x) < 0.03 for x in water) and len(inside) <= 2:
                continue
            out.append((lo, hi))
    return sorted(out, key=lambda r: -r[1])


def _runs(y: np.ndarray, thr: float, gap: int) -> list[tuple[int, int]]:
    """Läufe von Punkten über ``thr`` als (a, b); Lücken bis ``gap`` Punkte werden überbrückt."""
    runs: list[list[int]] = []
    for i in np.flatnonzero(y > thr):
        if runs and i - runs[-1][1] <= gap:
            runs[-1][1] = int(i)
        else:
            runs.append([int(i), int(i)])
    return [(a, b) for a, b in runs]


def integration_bounds(spec: Spectrum, regions: list[tuple[float, float]]) -> list[tuple[float, float]]:
    """Integrationsgrenzen zu Signalbereichen (gleiche Reihenfolge). Lorentzlinien haben lange Flanken: der
    knappe Signalbereich fasst je nach Linienbreite nur ~80 % der Fläche, große Signale mehr als kleine. Deshalb
    um 12 Hz verbreitern, höchstens bis zur Mitte zum Nachbarbereich und nicht in Lösungsmittellinien hinein."""
    ext, w = 12 / spec.mhz, 6 / spec.mhz
    sol = solvent_lines(spec)
    order = sorted(range(len(regions)), key=lambda k: regions[k][0])
    out: list[tuple[float, float]] = [(0.0, 0.0)] * len(regions)
    for pos, k in enumerate(order):
        lo, hi = sorted(regions[k])
        prev = sorted(regions[order[pos - 1]])[1] if pos else -np.inf
        nxt = sorted(regions[order[pos + 1]])[0] if pos + 1 < len(order) else np.inf
        lo2, hi2 = max(lo - ext, (prev + lo) / 2), min(hi + ext, (hi + nxt) / 2)
        for c in sol:
            if c + w <= lo:
                lo2 = max(lo2, c + w)
            if c - w >= hi:
                hi2 = min(hi2, c - w)
        out[k] = (min(lo2, lo), max(hi2, hi))
    return out


def bound_variants(spec: Spectrum, mults: list["Multiplet"], unit: float) -> dict[int, tuple[float, float, float]]:
    """Überlagerte Signale (Nachbarbereich näher als 24 Hz): H-Zahl mit knappen Grenzen (nur Signalbereich),
    üblichen Grenzen (``integration_bounds``) und vollen 12 Hz Flanke auch in den Nachbarn hinein.
    Index des Multipletts → (knapp, üblich, voll). Die Spanne zeigt, wie stark die H-Zahl an der Grenze hängt."""
    ext = 12 / spec.mhz
    regions = [(m.lo, m.hi) for m in mults]
    out = {}
    for k, ((lo, hi), (blo, bhi)) in enumerate(zip(regions, integration_bounds(spec, regions))):
        if unit and any(j != k and a - hi < 2 * ext and lo - b < 2 * ext for j, (a, b) in enumerate(regions)):
            out[k] = tuple(round(signal_integral(spec, a, b) / unit, 2)
                           for a, b in ((lo, hi), (blo, bhi), (lo - ext, hi + ext)))
    return out


def solvent_lines(spec: Spectrum, peaks: list[Peak] | None = None) -> list[float]:
    """Tatsächliche Lage von TMS und Lösungsmittel-Restsignal im Spektrum (Referenzierung kann leicht abweichen)."""
    key = solvent_key(spec.solvent)
    peaks = peaks if peaks is not None else pick_peaks(spec, snr=10, min_rel=0.015)
    out = []
    for x in [0.0] + (SOLVENTS[key].get(spec.nucleus, []) if key else []):
        near = [p for p in peaks if abs(p.ppm - x) < 0.04]
        if near:
            out.append(min(near, key=lambda p: abs(p.ppm - x)).ppm)
    return out


def signal_integral(spec: Spectrum, lo: float, hi: float) -> float:
    """Integral eines Signalbereichs ohne darin liegendes Lösungsmittel-Restsignal (z. B. CHCl3 bei 7.26 mitten
    in den Aromaten): die Lösungsmittellinie wird per Linienzerlegung bestimmt und abgezogen. Bereiche, die nur
    das Lösungsmittel umfassen (schmaler als 0,05 ppm), bleiben unverändert."""
    lo, hi = sorted((lo, hi))
    total = integrate(spec, lo, hi)
    if spec.nucleus != "1H" or hi - lo < 0.05:
        return total
    for c in solvent_lines(spec):
        if lo < c < hi and c != 0.0:
            lines, _ = deconvolve(spec, max(lo, c - 0.02), min(hi, c + 0.02))
            near = [l for l in lines if abs(l.ppm - c) * spec.mhz < 1.5]
            if near:
                line = max(near, key=lambda l: l.height)
                total -= line.area * solvent_share(spec, c, line.height)
    return total


SAT_13C = 0.00555  # Anteil je 13C-Satellit (1,1 % 13C, auf zwei Linien verteilt)


def solvent_share(spec: Spectrum, c: float, height: float) -> float:
    """Welcher Anteil der Linie bei ``c`` ist wirklich Lösungsmittel? Bei CHCl3 aus den 13C-Satelliten
    (±104,5 Hz, je 0,555 % der CHCl3-Linie): liegt ein Aromatensignal der Probe genau auf 7.26 (konzentrierte
    Probe), ist die Linie viel höher, als die Satelliten erlauben. Ohne CDCl3 oder ohne Aussage: 1.
    Der kleinere Satellit zählt (der andere kann auf einem Probensignal liegen); fehlen beide, gibt das Rauschen
    eine Obergrenze."""
    if solvent_key(spec.solvent) != "cdcl3" or abs(c - 7.26) > 0.05 or height <= 0:
        return 1.0
    sats = []
    for side in (-1, 1):
        x = c + side * 104.5 / spec.mhz
        pk = pick_peaks(spec, x - 4 / spec.mhz, x + 4 / spec.mhz, snr=3)
        if pk:
            sats.append(max(p.height for p in pk))
    top = min(sats) if sats else 3 * spec.noise()
    return float(min(1.0, max(0.0, top / (SAT_13C * height))))


def saturation_loss(flip_deg: float, tr: float, t1_slow: float = 3.0, t1_fast: float = 1.0) -> float:
    """Wie viel Signal verliert ein langsam relaxierendes H (Aromat, Olefin) gegenüber einem schnellen, wenn alle
    ``tr`` Sekunden mit ``flip_deg`` gepulst wird? Steady State: S ∝ (1 − E)/(1 − cos α·E), E = exp(−tr/T1).
    shortcut: T1 typischer kleiner Moleküle angenommen (3 s / 1 s), nicht gemessen; ein T1-Experiment wäre genauer."""
    c = math.cos(math.radians(flip_deg))

    def s(t1: float) -> float:
        e = math.exp(-tr / t1)
        return (1 - e) / (1 - c * e)

    return 1 - s(t1_slow) / s(t1_fast)


def quant_hint(spec: Spectrum) -> str | None:
    """Hinweis, wenn Pulswinkel und Wiederholzeit (D1 + AQ) des 1H-Spektrums keine quantitativen Integrale zulassen."""
    import nmrglue as ng
    if spec.nucleus != "1H" or not (spec.path / "acqus").is_file():
        return None
    acq = ng.bruker.read_acqus_file(str(spec.path))["acqus"]
    d1, aq = float(acq["D"][1]), float(acq["TD"]) / 2 / float(acq["SW_h"])
    flip = 30.0 if "30" in spec.pulprog else 90.0  # zg30 & Co.; sonst wie zg, zgpr, noesypr1d ein 90°-Puls
    loss = saturation_loss(flip, d1 + aq)
    if loss < 0.10:
        return None
    need = next(d for d in range(1, 61) if saturation_loss(flip, d + aq) < 0.05)
    return (f"Integrale nicht quantitativ: {flip:g}°-Puls alle {d1 + aq:.1f} s (D1 {d1:g} s + AQ {aq:.1f} s). "
            f"Langsam relaxierende H (Aromaten, Olefine) erscheinen bis ~{loss * 100:.0f} % zu klein. "
            f"Abhilfe: ein sicheres Integral kalibrieren oder neu messen mit D1 ≥ {need} s.")


def proton_unit(integrals: list[float], total_h: int | None = None) -> float:
    """Integral pro Proton. Mit ``total_h`` direkt; sonst die Einheit (ein Signal / 1, 2 oder 3), bei der die
    Integrale am besten ganzzahlig werden. Signale unter einer halben Einheit gelten als Verunreinigung."""
    ints = [i for i in integrals if i > 0]
    if not ints:
        return 1.0
    total = sum(ints)
    if total_h:
        # nicht einfach Summe / total_h: ein abgeschwächtes Signal (Wasserunterdrückung) verzerrte dann alle.
        # Gesucht ist die Einheit, bei der die Signale ganzzahlig werden und zusammen total_h ergeben.
        main = [i for i in ints if i >= 0.25 * float(np.median(ints))]
        tot = sum(main)

        def fit(u: float) -> float:
            return (sum(i * abs(i / u - round(i / u)) for i in main) / tot
                    + abs(sum(round(i / u) for i in main) - total_h) / total_h)

        return min({tot / total_h} | {i / k for i in main for k in range(1, 7)}, key=fit)

    def score(u: float) -> float:
        kept = [i for i in ints if i >= 0.5 * u]
        err = sum(i * abs(i / u - round(i / u)) for i in kept) / total
        # Verunreinigungen kosten, und jedes H kostet etwas: sonst passt eine halbe Einheit fast immer.
        # Wegwerfen kostet viel (4): ein echtes, nur abgeschwächtes Signal (Hα neben unterdrücktem Wasser bei
        # Leucin) darf die Einheit nicht verdoppeln.
        return err + 4 * (total - sum(kept)) / total + 0.01 * sum(kept) / u

    return min({i / k for i in ints for k in (1, 2, 3)}, key=score)


def _split_analyse(spec: Spectrum, lo: float, hi: float) -> list[Multiplet]:
    """Bereich auswerten; ergibt er nur „m“, an der größten Lücke (> 20 Hz) zwischen den Linien teilen und die
    Teile einzeln auswerten – so zerfallen zusammengewachsene Nachbarsignale (z. B. zwei Tripletts) wieder."""
    m = analyse_multiplet(spec, lo, hi)
    if m.kind != "m":
        return [m]
    xs = sorted(p.ppm for p in pick_peaks(spec, lo, hi, snr=5, min_rel=0.04))
    gaps = [(b - a, a, b) for a, b in zip(xs, xs[1:])]
    if not gaps or max(gaps)[0] * spec.mhz <= 12:
        return [m]
    g, a, b = max(gaps)
    sl = spec.window(a, b)
    cut = float(spec.ppm[sl][int(np.argmin(spec.real[sl]))])
    parts = _split_analyse(spec, lo, cut) + _split_analyse(spec, cut, hi)
    # 12–20 Hz könnte auch eine große Kopplung sein: nur teilen, wenn beide Teile saubere Muster ergeben
    # (zwei Dubletts wie die diastereotopen CH3 von Valin)
    if g * spec.mhz <= 20 and any(p.kind == "m" for p in parts):
        return [m]
    return parts


def auto_analyse(spec: Spectrum, total_h: int | None = None, min_rel: float = 0.015) -> list[Multiplet]:
    mults = sorted((m for lo, hi in signal_regions(spec, min_rel) for m in _split_analyse(spec, lo, hi)),
                   key=lambda m: -m.hi)
    for m, (lo, hi) in zip(mults, integration_bounds(spec, [(m.lo, m.hi) for m in mults])):
        m.integral = signal_integral(spec, lo, hi)
    # Einheit möglichst aus sauberen Multipletts 1. Ordnung: „m“ und s tragen oft Überlappung und Fremdsignale
    # s: oft Lösungsmittel, Wasser; winzige d/t/q sind Verunreinigungen und dürfen die Einheit nicht bestimmen
    clean = [m.integral for m in mults if m.kind not in ("m", "s")]
    clean = [i for i in clean if i >= 0.1 * max(clean)]
    u = proton_unit(clean if len(clean) >= 3 and not total_h else [m.integral for m in mults], total_h)
    for m in mults:
        m.nh = round(m.integral / u, 2)
    return [m for m in mults if m.nh >= 0.4]  # kleinere Signale: Verunreinigung, 13C-Satelliten


def peak_report(spec: Spectrum, peaks: list[Peak]) -> str:
    """Zeile für den Experimentalteil aus einer Peakliste (13C, 19F, 31P …): Lösungsmittel ausgelassen,
    Linien näher als 0,05 ppm zusammengefasst, z. B. ``¹³C NMR (126 MHz, CDCl3) δ 180.6, 140.8, 129.4.``"""
    key = solvent_key(spec.solvent)
    solv = SOLVENTS[key].get(spec.nucleus, []) if key else []
    tol = 1.0 if spec.nucleus == "13C" else 0.05
    xs = sorted((p.ppm for p in peaks if not any(abs(p.ppm - s) < tol for s in solv)), reverse=True)
    merged: list[list[float]] = []
    for x in xs:
        if merged and merged[-1][-1] - x < 0.05:
            merged[-1].append(x)
        else:
            merged.append([x])
    digits = 1 if spec.nucleus in ("13C", "77Se") else 2
    vals = ", ".join(f"{float(np.mean(g)):.{digits}f}" for g in merged)
    return f"{_nuc(spec.nucleus)} NMR ({spec.mhz:.0f} MHz, {spec.solvent or '?'}) δ {vals}."
