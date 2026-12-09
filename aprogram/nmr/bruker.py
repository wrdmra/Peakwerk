"""Bruker-Daten lesen (ADR-007): eine Stelle für Parameterdateien, FID/SER, 1r/2rr, Digitalfilter, FFT und
ppm-Achse. Liest über nmrglue; ein eigener Rust-Leser (rust/bruker-rs im Branch rust-port) war nicht schneller.
"""

from __future__ import annotations

from pathlib import Path

import nmrglue as ng
import numpy as np


def read_jcamp(path: Path | str) -> dict:
    """Parameterdatei (acqus, procs, …) als dict."""
    return ng.bruker.read_jcamp(str(path))


def read_acqus_file(path: Path | str) -> dict:
    """acqus, acqu2s, … eines Experimentordners: Dateiname → Parameter."""
    return ng.bruker.read_acqus_file(str(path))


def read(path: Path | str) -> tuple[dict, np.ndarray]:
    """FID (1D) oder SER (2D, Pseudo-2D): Parameter und komplexe Datenpunkte, bei 2D eine Zeile je Inkrement."""
    return ng.bruker.read(str(path))


def read_pdata(pdata: Path | str, all_components: bool = False) -> tuple[dict, np.ndarray | list[np.ndarray]]:
    """Spektrum aus pdata/<n>: 1r/1i bzw. 2rr (2ri, 2ir, 2ii), mit NC_proc skaliert."""
    return ng.bruker.read_pdata(str(pdata), all_components=all_components)


def remove_digital_filter(dic: dict, data: np.ndarray) -> np.ndarray:
    """Bruker-Digitalfilter entfernen."""
    return ng.bruker.remove_digital_filter(dic, data)


def fft(data: np.ndarray) -> np.ndarray:
    """FFT in NMR-Reihenfolge entlang der letzten Achse."""
    return ng.proc_base.fft(data)


def zf_size(data: np.ndarray, size: int) -> np.ndarray:
    """Mit Nullen auf ``size`` Punkte auffüllen."""
    return ng.proc_base.zf_size(data, size)


def ps(data: np.ndarray, p0: float = 0.0, p1: float = 0.0) -> np.ndarray:
    """Phasenkorrektur 0. und 1. Ordnung in Grad."""
    return ng.proc_base.ps(data, p0=p0, p1=p1)


def sp(data: np.ndarray, off: float = 0.0, end: float = 1.0, pow: float = 1.0) -> np.ndarray:
    """Verschobene Sinusglocke entlang der letzten Achse."""
    return ng.proc_base.sp(data, off=off, end=end, pow=pow)


def ppm_scale(dic: dict, n: int, indirect: bool = False) -> np.ndarray:
    """ppm-Achse mit ``n`` Punkten wie ``guess_udic`` + ``ppm_scale`` von nmrglue: direkte Dimension (acqus/procs)
    oder mit ``indirect`` die indirekte eines 2D (acqu2s/proc2s)."""
    acq = dic["acqu2s" if indirect else "acqus"]
    sw = acq["SW"] * acq["SFO1"] if indirect else acq["SW_h"]
    try:
        obs = dic["proc2s" if indirect else "procs"]["SF"]
        car = (acq["SFO1"] - obs) * 1e6
    except KeyError:
        obs, car = acq["SFO1"], acq["O1"]
    size, sw, obs, car = int(n), float(sw), float(obs), float(car)
    delta = -sw / (size * obs)
    first = car / obs - delta * size / 2.0
    return np.linspace(first, (size - 1) * delta + first, size)
