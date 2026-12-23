"""T1/T2-Auswertung aus Bruker-Pseudo-2D-Daten wie TopSpins T1/T2-Modul: T1 per Inversion Recovery (ser + vdlist),
T2 per CPMG (ser + vclist, Echozeit aus D20)."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np

from . import bruker, core

_UNITS = {"s": 1.0, "m": 1e-3, "u": 1e-6}


def is_relaxation(path: Path) -> bool:
    """Pseudo-2D mit Wartezeit- oder Schleifenliste: acqu2s + ser + vdlist/vclist im Experimentordner."""
    path = Path(path)
    return all((path / f).is_file() for f in ("acqu2s", "ser")) and kind(path) is not None


def kind(path: Path) -> str | None:
    """„T1“ bei vdlist (Inversion Recovery), „T2“ bei vclist (CPMG), sonst None."""
    path = Path(path)
    return "T1" if (path / "vdlist").is_file() else "T2" if (path / "vclist").is_file() else None


def read_times(path: Path) -> np.ndarray:
    """Zeiten in s: vdlist direkt, bei vclist Schleifenzahl × Echozeit 2·D20.
    shortcut: Dauer des 180°-Pulses im Echo vernachlässigt (µs gegen ms), wie bei den meisten cpmg-Programmen üblich."""
    import nmrglue as ng
    path = Path(path)
    if kind(path) == "T1":
        return read_vdlist(path)
    d = ng.bruker.read_acqus_file(str(path))["acqus"]["D"]
    return np.array([float(x) for x in (path / "vclist").read_text(errors="replace").split()]) * 2 * float(d[20])


def read_vdlist(path: Path) -> np.ndarray:
    """Wartezeiten in s; Einträge wie in TopSpin: Zahl mit optionaler Einheit s, m (ms), u (µs)."""
    out = []
    for line in (Path(path) / "vdlist").read_text(errors="replace").split():
        unit = _UNITS.get(line[-1].lower(), None)
        out.append(float(line[:-1]) * unit if unit else float(line))
    return np.array(out)


def load(path: Path, coordinates=None) -> core.Spectrum:
    """Alle Zeilen wie ein 1D-Spektrum verarbeiten (Fenster und SI aus procs). Angezeigt wird bei T1 die Zeile mit der
    längsten Wartezeit (voll relaxiert), bei T2 die mit der kürzesten; ihre Phase gilt für alle Zeilen."""
    import nmrglue as ng
    path = Path(path)
    acq = ng.bruker.read_acqus_file(str(path))
    dic, data = ng.bruker.read(str(path))
    delays = read_times(path) if coordinates is None else coordinates
    if coordinates is not None and len(np.atleast_2d(data)) != len(delays):
        raise ValueError('Gradientenliste und SER-Zeilen stimmen nicht überein.')
    data = np.atleast_2d(data)[: len(delays)]
    delays = delays[: len(data)]
    proc = core.read_proc(path)
    sw = float(core._p(dic, "acqus", "SW_h", 1.0))
    nuc = core._p(acq, "acqus", "NUC1", "1H")
    proc.setdefault("LB", 0.3 if nuc == "1H" else 1.0)
    rows = []
    for fid in data:
        fid = core.dc_correct(fid, int(proc.get("BC_mod", 0)))
        rows.append(core.apodize(fid, proc, sw))
    rows = ng.bruker.remove_digital_filter(dic, np.array(rows))
    size = int(proc.get("SI", 0)) or 2 * rows.shape[1]
    size = min(1 << int(np.ceil(np.log2(max(size, rows.shape[1], 2)))), 1 << 18)
    spec_rows = ng.proc_base.fft(ng.proc_base.zf_size(rows, size))[:, ::-1]
    ppm = np.asarray(bruker.ppm_scale(dic, spec_rows.shape[1]), dtype=np.float64)
    last = int(np.argmin(abs(delays)) if coordinates is not None else
               np.argmax(delays) if kind(path) == "T1" else np.argmin(delays))  # jeweils stärkstes, positives Signal
    s = core.Spectrum(path=path, complex_data=spec_rows[last], ppm=ppm, nucleus=nuc,
                      mhz=float(core._p(dic, "acqus", "SFO1", 0.0)), solvent=core._p(acq, "acqus", "SOLVENT"),
                      pulprog=core._p(acq, "acqus", "PULPROG", ""), title=f"{kind(path) or 'DOSY'}-Serie, {len(delays)} {'Stufen' if coordinates is not None else 'Zeiten'}",
                      from_fid=True, lb=proc["LB"], proc=proc, series=spec_rows, delays=delays)
    s.autophase()
    s.baseline = True
    s.update()
    return s


@dataclass
class T1Fit:
    lo: float
    hi: float
    t1: float  # Zeitkonstante in s (T1 bzw. T2)
    i0: float
    a: float  # Inversionsgrad, ideal 1 (bei T2 ohne Bedeutung: 0)
    ints: np.ndarray  # Integral je Wartezeit


def region_integral(y: np.ndarray, sl: slice) -> float:
    """Summe im Bereich über der Geraden zwischen seinen beiden Rändern (je 1/15 der Punkte, mindestens 3). Ein
    Nullpunkt aus dem ganzen Spektrum genügt nicht: eine örtliche Basislinie verfälscht schwache Signale je Stufe."""
    seg = y[sl]
    n = max(1, min(max(3, len(seg) // 15), len(seg) // 4))
    return float(np.sum(seg - np.linspace(seg[:n].mean(), seg[-n:].mean(), len(seg))))


def fit_t1(t: np.ndarray, y: np.ndarray) -> tuple[float, float, float]:
    """I(t) = I0·(1 − 2A·exp(−t/T1)) wie TopSpins Funktion „invrec“; gibt (T1, I0, A) zurück."""
    from scipy.optimize import least_squares
    i0 = float(y[np.argmax(t)])
    cross = t[np.argmin(np.abs(y))] if np.any(y < 0) else float(np.median(t))
    q0 = [max(cross / np.log(2), 1e-6), i0, 1.0]
    q = least_squares(lambda q: q[1] * (1 - 2 * q[2] * np.exp(-t / q[0])) - y, q0,
                      bounds=([1e-6, -np.inf, 0], [np.inf, np.inf, 1.5])).x
    return float(q[0]), float(q[1]), float(q[2])


def fit_t2(t: np.ndarray, y: np.ndarray) -> tuple[float, float]:
    """I(t) = I0·exp(−t/T2), einfacher exponentieller Abfall wie TopSpins „expdec“; gibt (T2, I0) zurück."""
    from scipy.optimize import least_squares
    i0 = float(y[np.argmin(t)])
    q0 = [max(float(np.median(t)), 1e-6), i0]
    q = least_squares(lambda q: q[1] * np.exp(-t / q[0]) - y, q0, bounds=([1e-6, -np.inf], [np.inf, np.inf])).x
    return float(q[0]), float(q[1])


def curve(f: T1Fit, t: np.ndarray, kind: str) -> np.ndarray:
    """Angepasste Kurve relativ zu I0."""
    return 1 - 2 * f.a * np.exp(-t / f.t1) if kind == "T1" else np.exp(-t / f.t1)


def t1_regions(spec: core.Spectrum, regions: list[tuple[float, float]]) -> list[T1Fit]:
    """T1 bzw. T2 je Integralbereich: Integral jeder (gleich gephasten) Zeile, dann Fit."""
    out = []
    for lo, hi in regions:
        sl = spec.window(lo, hi)
        ys = [spec.phased(r) for r in spec.series]
        ints = np.array([region_integral(y, sl) for y in ys])
        if kind(spec.path) == "T2":
            out.append(T1Fit(lo, hi, *fit_t2(spec.delays, ints), 0.0, ints))
        else:
            out.append(T1Fit(lo, hi, *fit_t1(spec.delays, ints), ints))
    return out
