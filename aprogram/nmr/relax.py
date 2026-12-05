"""T1-Auswertung (Inversion Recovery) aus Bruker-Pseudo-2D-Daten (ser + vdlist), wie TopSpins T1/T2-Modul."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import nmrglue as ng
import numpy as np
from scipy.optimize import least_squares

from . import core

_UNITS = {"s": 1.0, "m": 1e-3, "u": 1e-6}


def is_relaxation(path: Path) -> bool:
    """Pseudo-2D mit Wartezeitliste: acqu2s + ser + vdlist im Experimentordner."""
    path = Path(path)
    return all((path / f).is_file() for f in ("acqu2s", "ser", "vdlist"))


def read_vdlist(path: Path) -> np.ndarray:
    """Wartezeiten in s; Einträge wie in TopSpin: Zahl mit optionaler Einheit s, m (ms), u (µs)."""
    out = []
    for line in (Path(path) / "vdlist").read_text(errors="replace").split():
        unit = _UNITS.get(line[-1].lower(), None)
        out.append(float(line[:-1]) * unit if unit else float(line))
    return np.array(out)


def load(path: Path) -> core.Spectrum:
    """Alle Zeilen wie ein 1D-Spektrum verarbeiten (Fenster und SI aus procs). Angezeigt wird die Zeile mit der
    längsten Wartezeit (voll relaxiert, positiv); ihre Phase gilt für alle Zeilen."""
    path = Path(path)
    acq = ng.bruker.read_acqus_file(str(path))
    dic, data = ng.bruker.read(str(path))
    delays = read_vdlist(path)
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
    udic = ng.bruker.guess_udic(dic, spec_rows)
    ppm = np.asarray(ng.fileiobase.uc_from_udic(udic, 1).ppm_scale(), dtype=np.float64)
    last = int(np.argmax(delays))
    s = core.Spectrum(path=path, complex_data=spec_rows[last], ppm=ppm, nucleus=nuc,
                      mhz=float(core._p(dic, "acqus", "SFO1", 0.0)), solvent=core._p(acq, "acqus", "SOLVENT"),
                      pulprog=core._p(acq, "acqus", "PULPROG", ""), title=f"T1-Serie, {len(delays)} Wartezeiten",
                      from_fid=True, lb=proc["LB"], proc=proc, series=spec_rows, delays=delays)
    s.autophase()
    s.baseline = True
    s.update()
    return s


@dataclass
class T1Fit:
    lo: float
    hi: float
    t1: float  # s
    i0: float
    a: float  # Inversionsgrad, ideal 1
    ints: np.ndarray  # Integral je Wartezeit


def fit_t1(t: np.ndarray, y: np.ndarray) -> tuple[float, float, float]:
    """I(t) = I0·(1 − 2A·exp(−t/T1)) wie TopSpins Funktion „invrec“; gibt (T1, I0, A) zurück."""
    i0 = float(y[np.argmax(t)])
    cross = t[np.argmin(np.abs(y))] if np.any(y < 0) else float(np.median(t))
    q0 = [max(cross / np.log(2), 1e-6), i0, 1.0]
    q = least_squares(lambda q: q[1] * (1 - 2 * q[2] * np.exp(-t / q[0])) - y, q0,
                      bounds=([1e-6, -np.inf, 0], [np.inf, np.inf, 1.5])).x
    return float(q[0]), float(q[1]), float(q[2])


def t1_regions(spec: core.Spectrum, regions: list[tuple[float, float]]) -> list[T1Fit]:
    """T1 je Integralbereich: Integral jeder (gleich gephasten) Zeile, dann Fit."""
    out = []
    for lo, hi in regions:
        sl = spec.window(lo, hi)
        ys = [spec.phased(r) for r in spec.series]
        ints = np.array([float(np.sum(y[sl] - np.median(y))) for y in ys])
        out.append(T1Fit(lo, hi, *fit_t1(spec.delays, ints), ints))
    return out
