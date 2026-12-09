"""Bruker-Daten lesen (ADR-007): Parameterdateien, 1D-FID und 1r/1i, Digitalfilter, FFT und ppm-Achse.

Mit dem Rust-Modul aus rust/bruker-rs liest aprogram ohne nmrglue; ohne Build (oder mit APROGRAM_PYTHON_ONLY=1)
gelten die nmrglue-Funktionen. Rückgaben wie nmrglue 0.12, geprüft in tests/test_bruker.py.
"""

from __future__ import annotations

import math
import os
from pathlib import Path

import nmrglue as ng
import numpy as np

try:
    import bruker_rs as _rs
except ImportError:
    _rs = None
if os.environ.get("APROGRAM_PYTHON_ONLY"):
    _rs = None


def read_jcamp(path: Path | str) -> dict:
    """Parameterdatei (acqus, procs, …) als dict wie ``nmrglue.bruker.read_jcamp``."""
    return _rs.read_jcamp(str(path)) if _rs else ng.bruker.read_jcamp(str(path))


def read_acqus_file(path: Path | str) -> dict:
    """acqus, acqu2s, … eines Experimentordners: Dateiname → Parameter."""
    if not _rs:
        return ng.bruker.read_acqus_file(str(path))
    return {f: read_jcamp(Path(path) / f) for f in ("acqus", "acqu2s", "acqu3s", "acqu4s") if (Path(path) / f).is_file()}


def _procs(path: Path) -> dict:
    """procs-Dateien wie ``nmrglue.bruker.read_procs_file``: im Ordner selbst, sonst in pdata/1 (oder dem ersten
    pdata-Unterordner)."""
    names = ("procs", "proc2s", "proc3s", "proc4s")
    folder = path
    if not any((path / f).is_file() for f in names) and (path / "pdata").is_dir():
        subs = next(os.walk(path / "pdata"))[1]
        folder = path / "pdata" / ("1" if "1" in subs else subs[0]) if subs else path
    return {f: read_jcamp(folder / f) for f in names if (folder / f).is_file()}


def read(path: Path | str) -> tuple[dict, np.ndarray]:
    """FID (1D) oder SER (2D, Pseudo-2D) wie ``nmrglue.bruker.read``: Parameter (procs, acqus, acqu2s) und
    komplexe Datenpunkte, bei 2D eine Zeile je Inkrement.
    shortcut: die Form folgt aus TD, TD2 und der Dateigröße, nicht aus den Schleifen im Pulsprogramm (nmrglue liest
    sie zusätzlich, bei üblichen 2D-Programmen ergibt sich dieselbe Form); 3D und unvollständige FIDs liest nmrglue."""
    path = Path(path)
    two_d = (path / "acqu2s").is_file()
    name = "ser" if two_d else "fid"
    if not _rs or not (path / name).is_file() or (path / "acqu3s").is_file():
        return ng.bruker.read(str(path))
    dic = {**_procs(path), **read_acqus_file(path)}
    acq = dic.get("acqus", {})
    aq_mod = acq.get("AQ_mod", 0)
    if aq_mod not in (0, 1, 2, 3):
        raise ValueError("Unknown Acquisition Mode")
    isfloat = acq.get("DTYPA") == 2
    cplex = aq_mod in (1, 3)
    size = 8 if isfloat else 4
    td = int(math.ceil(float(acq.get("TD", 1024)) / (1024 / size)) * (1024 / size))  # Zeilen auf 1 KiB aufgerundet
    fsize = (path / name).stat().st_size
    dic["FILE_SIZE"] = fsize
    data = _rs.read_binary(str(path / name), acq.get("BYTORDA") == 1, isfloat, cplex)
    n = td // 2 if cplex else td
    if not two_d:
        return (dic, data) if len(data) == n else ng.bruker.read(str(path))
    # Form wie nmrglue.bruker.guess_shape ohne Pulsprogramm: (Blöcke, Zeilen je Block, TD2, Punkte)
    td2 = int(dic["acqu2s"].get("TD", 0))
    if td2 <= 0 or len(data) % n:
        return ng.bruker.read(str(path))
    s1 = fsize // (td * td2 * size)
    s0 = fsize // (td * td2 * s1 * size) if s1 else 0
    shape = [s for s in (s0, s1, td2) if s > 1] + [n]
    try:
        return dic, data.reshape(shape)
    except ValueError:
        return dic, data.reshape(-1, n)


def read_pdata(pdata: Path | str, all_components: bool = False) -> tuple[dict, np.ndarray | list[np.ndarray]]:
    """Spektrum aus pdata/<n> wie ``nmrglue.bruker.read_pdata``: 1r/1i bzw. 2rr (2ri, 2ir, 2ii), mit NC_proc
    skaliert; 2D in Blöcken (XDIM) gespeichert und hier umsortiert."""
    pdata = Path(pdata)
    two_d = not (pdata / "1r").is_file() and (pdata / "2rr").is_file()
    if not _rs or not ((pdata / "1r").is_file() or two_d):
        return ng.bruker.read_pdata(str(pdata), all_components=all_components)
    dic = {f: read_jcamp(pdata / f) for f in ("procs", "proc2s", "proc3s", "proc4s") if (pdata / f).is_file()}
    if (pdata.parent.parent).is_dir():
        dic = {**dic, **read_acqus_file(pdata.parent.parent)}
    pr = dic.get("procs", {})
    names = (["2rr", "2ri", "2ir", "2ii"] if all_components else ["2rr"]) if two_d else \
        (["1r", "1i"] if all_components else ["1r"])
    files = [f for f in names if (pdata / f).is_file()]
    try:
        scale = np.power(2.0, -float(pr["NC_proc"]))
    except KeyError:
        scale = 1
    data = [_rs.read_pdata_binary(str(pdata / f), pr.get("BYTORDP") == 1, pr.get("DTYPP") == 2) for f in files]
    if two_d:
        p2 = dic.get("proc2s", {})
        if "proc3s" in dic or not all(k in p for p in (pr, p2) for k in ("SI", "XDIM")):
            return ng.bruker.read_pdata(str(pdata), all_components=all_components)
        try:
            data = [_rs.reorder_submatrix(d, (p2["SI"], pr["SI"]), (p2["XDIM"], pr["XDIM"])) for d in data]
        except ValueError:  # unvollständige Datei oder SI kein Vielfaches von XDIM
            return ng.bruker.read_pdata(str(pdata), all_components=all_components)
    data = [d / scale for d in data]
    return dic, data[0] if len(data) == 1 else data


def remove_digital_filter(dic: dict, data: np.ndarray) -> np.ndarray:
    """Bruker-Digitalfilter entfernen wie ``nmrglue.bruker.remove_digital_filter``."""
    if not _rs or data.ndim > 2:
        return ng.bruker.remove_digital_filter(dic, data)
    acq = dic.get("acqus")
    if acq is None:
        raise ValueError("dictionary does not contain acqus parameters")
    for k in ("DECIM", "DSPFVS"):
        if k not in acq:
            raise ValueError(f"dictionary does not contain {k} parameter")
    return _rs.rm_dig_filter(np.ascontiguousarray(data, dtype=complex), float(acq["DECIM"]), int(acq["DSPFVS"]),
                             float(acq.get("GRPDLY", 0)))


def fft(data: np.ndarray) -> np.ndarray:
    """FFT in NMR-Reihenfolge entlang der letzten Achse wie ``nmrglue.proc_base.fft``."""
    if not _rs or data.ndim > 2:
        return ng.proc_base.fft(data)
    return _rs.fft(np.ascontiguousarray(data, dtype=complex))


def zf_size(data: np.ndarray, size: int) -> np.ndarray:
    """Mit Nullen auf ``size`` Punkte auffüllen (``nmrglue.proc_base.zf_size``)."""
    pad = np.zeros(list(data.shape[:-1]) + [int(size - data.shape[-1])], dtype=data.dtype)
    return np.concatenate((data, pad), axis=-1)


def ps(data: np.ndarray, p0: float = 0.0, p1: float = 0.0) -> np.ndarray:
    """Phasenkorrektur 0. und 1. Ordnung in Grad (``nmrglue.proc_base.ps``)."""
    p0, p1 = p0 * np.pi / 180.0, p1 * np.pi / 180.0
    size = data.shape[-1]
    return np.exp(1.0j * (p0 + (p1 * np.arange(size) / size))).astype(data.dtype) * data


def sp(data: np.ndarray, off: float = 0.0, end: float = 1.0, pow: float = 1.0) -> np.ndarray:
    """Verschobene Sinusglocke entlang der letzten Achse (``nmrglue.proc_base.sp``)."""
    size = data.shape[-1]
    apod = np.power(np.sin(np.pi * off + np.pi * (end - off) * np.arange(size) / (size - 1)).astype(data.dtype),
                    pow).astype(data.dtype)
    return apod * data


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
