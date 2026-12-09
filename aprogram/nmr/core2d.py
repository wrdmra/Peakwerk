"""2D-NMR ohne GUI: Bruker-2D laden (pdata/1/2rr oder ser), Rauschen, Kreuzpeaks."""

from __future__ import annotations

import os
from dataclasses import dataclass, replace
from pathlib import Path

import nmrglue as ng
import numpy as np
from scipy.ndimage import label, maximum_filter, minimum_filter
from scipy.ndimage import sum as label_sum

from . import bruker
from .core import _p

FNMODE_ECHO_ANTIECHO = 6
FNMODE_STATES = (4, 5)


def experiment_type(pulprog: str, f1: str, f2: str) -> str:
    p = pulprog.lower()
    for key, name in (("cosy", "COSY"), ("tocsy", "TOCSY"), ("mlev", "TOCSY"), ("dipsi", "TOCSY"),
                      ("noesy", "NOESY"), ("roesy", "ROESY"), ("hmbc", "HMBC"), ("hsqc", "HSQC"), ("hmqc", "HMQC")):
        if key in p:
            return name
    if f1 != f2:  # Bruker-Kurzname inv4gp… usw.: lr/lplrnd = Fernkopplung
        return "HMBC" if ("lr" in p or "lplrnd" in p) else "HSQC"
    return "2D"


@dataclass
class Spectrum2D:
    """``data[i, j]``: Zeile i = F1 (oben = höchste ppm), Spalte j = F2 (links = höchste ppm)."""

    path: Path
    data: np.ndarray
    f1: np.ndarray  # ppm, absteigend
    f2: np.ndarray
    nuc1: str  # F1
    nuc2: str  # F2
    mhz2: float
    solvent: str | None
    pulprog: str
    kind: str
    from_ser: bool
    sym: bool = False  # symmetrisiert

    @property
    def signed(self) -> bool:
        """Phasensensitiv mit Vorzeichen (z. B. editiertes HSQC: CH2 negativ)."""
        return bool(self.data.min() < -0.2 * self.data.max())

    def noise(self) -> float:
        """Rauschen: Median der Standardabweichungen von 16×16 Blöcken (die meisten sind signalfrei)."""
        rows = np.array_split(self.data, 16, axis=0)
        return float(np.median([np.std(b) for r in rows for b in np.array_split(r, 16, axis=1)])) or 1e-12

    def shift(self, d1: float = 0.0, d2: float = 0.0) -> None:
        self.f1 = self.f1 + d1
        self.f2 = self.f2 + d2


def _axis(p: dict, n: int) -> np.ndarray:
    return p["OFFSET"] - np.arange(n) * p["SW_p"] / p["SF"] / n


def load(path: Path, from_ser: bool = False) -> Spectrum2D:
    path = Path(path)
    pdata = path / "pdata" / "1"
    acq = bruker.read_acqus_file(path)
    meta = dict(
        path=path,
        nuc1=_p(acq, "acqu2s", "NUC1", "1H"),
        nuc2=_p(acq, "acqus", "NUC1", "1H"),
        solvent=_p(acq, "acqus", "SOLVENT"),
        pulprog=_p(acq, "acqus", "PULPROG", ""),
    )
    meta["kind"] = experiment_type(meta["pulprog"], meta["nuc1"], meta["nuc2"])
    if not from_ser and (pdata / "2rr").is_file():
        dic, data = ng.bruker.read_pdata(str(pdata))
        data = np.asarray(data, dtype=np.float64)
        return Spectrum2D(data=data, f1=_axis(dic["proc2s"], data.shape[0]), f2=_axis(dic["procs"], data.shape[1]),
                          mhz2=float(dic["procs"]["SF"]), from_ser=False, **meta)
    if not (path / "ser").is_file():
        raise FileNotFoundError(f"Weder pdata/1/2rr noch ser in {path}")
    return _from_ser(path, meta)


def _f1(x: np.ndarray, size: int) -> np.ndarray:
    x = ng.proc_base.sp(x.T, off=0.5, end=1.0, pow=2)
    return np.asarray(ng.proc_base.fft(ng.proc_base.zf_size(x, size)).T)


def _from_ser(path: Path, meta: dict, size: tuple[int, int] = (1024, 2048)) -> Spectrum2D:
    """Betragsspektrum aus der SER (wie ailsa.case.rawproc.process_2d): quadrierter Sinus in beiden
    Dimensionen, Zero-Filling, Echo-Antiecho bzw. States kombiniert. Vorzeichen gehen verloren."""
    dic, data = ng.bruker.read(str(path))
    data = ng.bruker.remove_digital_filter(dic, data)
    fnmode = int(_p(dic, "acqu2s", "FnMODE", 0) or 0)
    data = ng.proc_base.sp(data, off=0.5, end=1.0, pow=2)
    data = ng.proc_base.fft(ng.proc_base.zf_size(data, size[1]))[:, ::-1]
    if fnmode == FNMODE_ECHO_ANTIECHO:
        echo, antiecho = data[::2], data[1::2]
        real, imag = echo + antiecho, -1j * (echo - antiecho)
    elif fnmode in FNMODE_STATES:
        real, imag = data[::2], data[1::2]
    else:
        real, imag = data, None
    if imag is None:
        mag = np.abs(_f1(real, size[0]))
    else:
        mag = np.sqrt(np.abs(_f1(real.real + 1j * imag.real, size[0])) ** 2
                      + np.abs(_f1(real.imag + 1j * imag.imag, size[0])) ** 2)
    if fnmode in FNMODE_STATES + (FNMODE_ECHO_ANTIECHO,) or fnmode == 0:
        mag = mag[::-1]  # F1 wie in TopSpin: Zeile 0 = höchste ppm
    udic = ng.bruker.guess_udic(dic, mag)
    f1 = np.asarray(ng.fileiobase.uc_from_udic(udic, 0).ppm_scale(), dtype=np.float64)
    f2 = np.asarray(ng.fileiobase.uc_from_udic(udic, 1).ppm_scale(), dtype=np.float64)
    return Spectrum2D(data=mag.astype(np.float64), f1=f1, f2=f2, mhz2=float(_p(dic, "acqus", "SFO1", 0.0)),
                      from_ser=True, **meta)


PROJECTIONS = ["1D-Spektrum der Probe", "Betrag-Maximum", "positiv (projp)", "negativ (projn)", "Summe (sum)"]


def projection(spec: Spectrum2D, axis: int, mode: int) -> np.ndarray:
    """Projektion wie TopSpin: ``axis`` 0 = über F1 (Ergebnis entlang F2, f2proj…), 1 = über F2 (entlang F1).
    ``mode`` = Index in PROJECTIONS ab 1: Betrag-Maximum, positives Maximum (projp), negatives Maximum als
    positiver Wert (projn), Summe (sum, kann negativ sein)."""
    d = spec.data
    if mode == 2:
        return np.clip(d.max(axis=axis), 0, None)
    if mode == 3:
        return np.clip(-d.min(axis=axis), 0, None)
    if mode == 4:
        return d.sum(axis=axis)
    return np.abs(d).max(axis=axis)


def symmetrize(spec: Spectrum2D) -> Spectrum2D:
    """Wie TopSpin ``sym``: F1 auf das F2-Raster bringen (quadratisch), dann von jedem an der Diagonale
    gespiegelten Punktpaar den betragsmäßig kleineren Wert behalten. Echte Kreuzpeaks liegen symmetrisch
    und bleiben, t1-Rauschstreifen und einseitige Artefakte verschwinden. Nur homonuklear."""
    if spec.nuc1 != spec.nuc2:
        raise ValueError("Symmetrisieren geht nur bei homonuklearen Spektren (COSY, TOCSY, NOESY …)")
    ax = spec.f2
    x1 = spec.f1[::-1]  # np.interp braucht steigende x
    sq = np.stack([np.interp(ax, x1, col[::-1], left=0.0, right=0.0) for col in spec.data.T], axis=1)
    sq = np.where(np.abs(sq) <= np.abs(sq.T), sq, sq.T)
    return replace(spec, data=sq, f1=ax.copy(), sym=True)


@dataclass
class CrossPeak:
    f2: float
    f1: float
    height: float  # mit Vorzeichen
    volume: float = 0.0  # Volumenintegral (mit Vorzeichen), siehe volumes()


def pick_peaks(spec: Spectrum2D, threshold: float, size: int = 5) -> list[CrossPeak]:
    """Lokale Maxima (und bei Vorzeichen auch Minima) über ``threshold`` (Absolutwert)."""
    d = spec.data
    # t1-Rauschen: Streifen entlang F1 an starken Signalen; ein Kreuzpeak muss deutlich über seiner Spalte liegen
    streak = 1.4826 * np.median(np.abs(d), axis=0)[None, :]
    out = []
    for sign, filt in ((1, maximum_filter), (-1, minimum_filter)):
        if sign < 0 and not spec.signed:
            break
        ext = filt(d, size=size, mode="nearest")
        ii, jj = np.nonzero((d == ext) & (sign * d > threshold) & (np.abs(d) > 6 * streak))
        out += [CrossPeak(float(spec.f2[j]), float(spec.f1[i]), float(d[i, j])) for i, j in zip(ii, jj)]
    out = _merge(out, 0.03, 0.03 if spec.nuc1 == "1H" else 0.6)
    if spec.kind in ("COSY", "TOCSY", "NOESY", "ROESY"):  # Diagonale ist kein Kreuzpeak
        tol = 2.5 * abs(spec.f2[1] - spec.f2[0]) + 2.5 * abs(spec.f1[1] - spec.f1[0])
        out = [p for p in out if abs(p.f1 - p.f2) > tol]
    return sorted(out, key=lambda p: (-p.f2, -p.f1))


def box_integral(spec: Spectrum2D, f2a: float, f2b: float, f1a: float, f1b: float) -> float:
    """Summe aller Punkte im Rechteck (beide Vorzeichen), wie TopSpin int2d mit rechteckigen Bereichen."""
    j = np.flatnonzero((spec.f2 >= min(f2a, f2b)) & (spec.f2 <= max(f2a, f2b)))
    i = np.flatnonzero((spec.f1 >= min(f1a, f1b)) & (spec.f1 <= max(f1a, f1b)))
    return float(spec.data[np.ix_(i, j)].sum()) if len(i) and len(j) else 0.0


def volumes(spec: Spectrum2D, peaks: list[CrossPeak], level: float) -> None:
    """Volumenintegral jedes Kreuzpeaks (wie TopSpin int2d mit Konturbereichen): Summe über das zusammenhängende
    Gebiet um den Peak, in dem das Signal mit gleichem Vorzeichen über ``level`` liegt. Verschmelzen zwei Peaks
    bei dieser Schwelle, teilen sie sich ein Gebiet (dann die Konturschwelle erhöhen). Der Rand unter der
    Schwelle fehlt (bei Gaußform der Anteil Schwelle/Höhe): schwache Peaks kommen etwas zu klein heraus.
    Setzt ``p.volume``."""
    d = spec.data
    lab = {s: label(s * d >= level)[0] for s in (1, -1)}
    for p in peaks:
        s = 1 if p.height >= 0 else -1
        i, j = int(np.argmin(np.abs(spec.f1 - p.f1))), int(np.argmin(np.abs(spec.f2 - p.f2)))
        # zusammengefasste Multipletts: die Lage ist ein Mittel und liegt evtl. zwischen den Linien
        win = (slice(max(i - 3, 0), i + 4), slice(max(j - 3, 0), j + 4))
        cand = np.where(lab[s][win] > 0, s * d[win], -np.inf)
        if not np.isfinite(cand.max()):
            p.volume = 0.0
            continue
        k = lab[s][win][np.unravel_index(int(np.argmax(cand)), cand.shape)]
        p.volume = float(label_sum(d, lab[s], k))


def _merge(peaks: list[CrossPeak], tol2: float, tol1: float) -> list[CrossPeak]:
    """Maxima eines Multipletts (Linien der J-Aufspaltung) zu einem Kreuzpeak zusammenfassen:
    Lage = intensitätsgewichtetes Mittel, Höhe = stärkste Linie. Vorzeichen bleiben getrennt."""
    groups: list[list[CrossPeak]] = []
    for p in sorted(peaks, key=lambda p: -abs(p.height)):
        g = next((g for g in groups if np.sign(g[0].height) == np.sign(p.height)
                  and any(abs(q.f2 - p.f2) < tol2 and abs(q.f1 - p.f1) < tol1 for q in g)), None)
        if g is None:
            groups.append([p])
        else:
            g.append(p)
    out = []
    for g in groups:
        w = np.abs([q.height for q in g])
        out.append(CrossPeak(float(np.average([q.f2 for q in g], weights=w)),
                             float(np.average([q.f1 for q in g], weights=w)), g[0].height))
    return out


# Rust-Port aus rust/nmr2d-rs (alle aufgezeichneten Fälle gleich, ADR-006); ohne Build gilt die Fassung oben.
try:  # APROGRAM_PYTHON_ONLY=1: nur Python, z. B. zum Aufzeichnen des Originals für rust-anything
    import nmr2d_rs as _rs
except ImportError:
    _rs = None
if _rs is not None and not os.environ.get("APROGRAM_PYTHON_ONLY"):
    experiment_type = _rs.experiment_type  # noqa: F811
