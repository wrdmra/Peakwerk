"""LC-MS-Lauf: alle Scans mit Retentionszeit, TIC/Basispeak/EIC, Spektrum je Zeitbereich und MS2-Liste (ohne GUI)."""

from __future__ import annotations

import base64
import re
import zlib
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from . import core


@dataclass
class Run:
    """Ein Lauf. Je Scan: Zeit (s), MS-Stufe, Polarität (+1/-1/0 unbekannt), Vorläufer-m/z (MS2, sonst nan) und Peaks."""
    rt: np.ndarray
    level: np.ndarray
    polarity: np.ndarray
    precursor: np.ndarray
    mz: list[np.ndarray] = field(repr=False)
    inten: list[np.ndarray] = field(repr=False)

    # ---------------------------------------------------------------- Chromatogramme

    def ms1(self) -> np.ndarray:
        return np.flatnonzero(self.level == 1)

    @property
    def is_lc(self) -> bool:
        """Mehr als ein MS1-Scan über eine Zeitspanne; sonst Direkteinspritzung (ein gemitteltes Spektrum)."""
        i = self.ms1()
        return len(i) > 1 and float(self.rt[i].max() - self.rt[i].min()) > 0

    def tic(self) -> tuple[np.ndarray, np.ndarray]:
        i = self.ms1()
        return self.rt[i], np.array([self.inten[k].sum() for k in i])

    def bpc(self) -> tuple[np.ndarray, np.ndarray]:
        i = self.ms1()
        return self.rt[i], np.array([self.inten[k].max(initial=0.0) for k in i])

    def eic(self, mz: float, ppm: float = 10.0) -> tuple[np.ndarray, np.ndarray]:
        """Spur von ``mz`` ± ``ppm`` (Summe der Intensitäten im Fenster je MS1-Scan)."""
        i = self.ms1()
        tol = mz * ppm * 1e-6
        y = [self.inten[k][(self.mz[k] >= mz - tol) & (self.mz[k] <= mz + tol)].sum() for k in i]
        return self.rt[i], np.array(y)

    # ---------------------------------------------------------------- Spektren

    def _scans(self, t0: float | None, t1: float | None) -> list[int]:
        i = self.ms1()
        if t0 is None or t1 is None:
            return list(i)
        lo, hi = sorted((t0, t1))
        sel = [k for k in i if lo <= self.rt[k] <= hi]
        if not sel and len(i):  # Klick zwischen zwei Scans: der nächste
            sel = [int(i[np.argmin(np.abs(self.rt[i] - (lo + hi) / 2))])]
        return sel

    def spectrum(self, t0: float | None = None, t1: float | None = None, bg: tuple[float, float] | None = None,
                 tol_ppm: float = 10.0) -> tuple[np.ndarray, np.ndarray]:
        """MS1-Spektrum des Zeitbereichs (gemittelt mit ``core._average``); ohne Bereich alle Scans. ``bg`` = Zeitbereich
        des Untergrunds, dessen gemitteltes Spektrum abgezogen wird (negative Werte entfallen)."""
        x, y = core._average([(self.mz[k], self.inten[k]) for k in self._scans(t0, t1)], tol_ppm)
        if bg is None:
            return x, y
        bx, by = core._average([(self.mz[k], self.inten[k]) for k in self._scans(*bg)], tol_ppm)
        if not len(bx):  # leerer Untergrund: nichts abzuziehen
            return x, y
        # shortcut: Abzug nur gegen den nächsten Untergrund-Peak innerhalb der Toleranz (Profil-Scans sind beim Lesen zentroidiert); Feinabzug nachrüsten bei Bedarf
        j = np.searchsorted(bx, x)
        lo, hi = np.clip(j - 1, 0, len(bx) - 1), np.clip(j, 0, len(bx) - 1)
        near = np.where(np.abs(bx[lo] - x) <= np.abs(bx[hi] - x), lo, hi)
        hit = np.abs(bx[near] - x) <= x * tol_ppm * 1e-6
        y = y - np.where(hit, by[near], 0.0)
        keep = y > 0
        return x[keep], y[keep]

    def ms2_list(self) -> list[tuple[int, float, float]]:
        """MS2-Scans: (Scan-Nummer, Zeit s, Vorläufer-m/z)."""
        return [(int(k), float(self.rt[k]), float(self.precursor[k])) for k in np.flatnonzero(self.level == 2)]

    def scan(self, k: int) -> tuple[np.ndarray, np.ndarray]:
        order = np.argsort(self.mz[k])
        return self.mz[k][order].astype(float), self.inten[k][order].astype(float)

    def majority_polarity(self) -> int:
        return int(np.sign(self.polarity[self.ms1()].sum())) if len(self.ms1()) else 0


def eic_masses(f: dict[str, int], positive: bool = True) -> list[float]:
    """EIC-Vorschlag aus einer Formel: [M+H]⁺ und [M+Na]⁺ (negativ: [M−H]⁻)."""
    return [core.mz(f, a) for a in (("[M+H]+", "[M+Na]+") if positive else ("[M-H]-",))]


# ----------------------------------------------------------------------------- Einlesen

def _build(rows: list[tuple]) -> Run:
    if not any(r[1] == 1 and len(r[5]) for r in rows):
        raise ValueError("Keine MS1-Scans mit Daten")
    rt, lv, pol, pre, mz, it = zip(*rows)
    return Run(np.array(rt, float), np.array(lv, int), np.array(pol, int), np.array(pre, float),
               list(mz), list(it))


def _duration(text: str) -> float:
    """mzXML-Zeit „PT1.63S“ (ISO 8601) in Sekunden; auch H/M-Anteile."""
    m = re.fullmatch(r"P(?:T(?:([\d.]+)H)?(?:([\d.]+)M)?(?:([\d.]+)S)?)", text.strip())
    if not m:
        raise ValueError(f"Zeit nicht lesbar: {text}")
    h, mi, s = (float(g) if g else 0.0 for g in m.groups())
    return 3600 * h + 60 * mi + s


def read_mzxml_run(path: Path) -> Run:
    import xml.etree.ElementTree as ET

    rows = []
    try:
        for _, el in ET.iterparse(path):
            if el.tag.rsplit("}", 1)[-1] != "scan":
                continue
            kids = {c.tag.rsplit("}", 1)[-1]: c for c in el}
            pk = kids.get("peaks")
            if pk is not None and (pk.text or "").strip() and el.get("retentionTime"):
                raw = base64.b64decode(pk.text)
                if pk.get("compressionType") == "zlib":
                    raw = zlib.decompress(raw)
                a = np.frombuffer(raw, dtype=">f8" if pk.get("precision") == "64" else ">f4").reshape(-1, 2)
                pm = kids.get("precursorMz")
                rows.append((_duration(el.get("retentionTime")), int(el.get("msLevel", "1")),
                             {"+": 1, "-": -1}.get(el.get("polarity", ""), 0),
                             float(pm.text) if pm is not None and (pm.text or "").strip() else np.nan,
                             *((a[:, 0].astype(float), a[:, 1].astype("f4")) if el.get("centroided") != "0"
                               else core.centroid_profile(a[:, 0], a[:, 1]))))
            el.clear()
    except (ET.ParseError, zlib.error) as e:
        raise ValueError(f"mzXML nicht lesbar ({Path(path).name}): {e}") from e
    return _build(rows)


def read_mzml_run(path: Path) -> Run:
    import xml.etree.ElementTree as ET

    def tag(e):
        return e.tag.rsplit("}", 1)[-1]

    def acc(el):
        return {c.get("accession", ""): c for c in el if tag(c) == "cvParam"}

    groups, rows = {}, []
    try:
        with core._xml_open(path) as fh:
            for _, el in ET.iterparse(fh):
                t = tag(el)
                if t == "referenceableParamGroup":
                    groups[el.get("id")] = acc(el)
                if t != "spectrum":
                    continue
                cv = {}
                for c in el:
                    if tag(c) == "referenceableParamGroupRef":
                        cv.update(groups.get(c.get("ref"), {}))
                cv.update(acc(el))
                arrays = {}
                start, prec = None, np.nan
                for e in el.iter():
                    te = tag(e)
                    if te == "scan":
                        c = acc(e).get("MS:1000016")
                        if c is not None:
                            start = float(c.get("value")) * (60.0 if c.get("unitAccession") == "UO:0000031" else 1.0)
                    elif te == "selectedIon":
                        c = acc(e).get("MS:1000744")
                        if c is not None:
                            prec = float(c.get("value"))
                    elif te == "binaryDataArray":
                        a = acc(e)
                        kind = "mz" if "MS:1000514" in a else "int" if "MS:1000515" in a else None
                        b = next((c for c in e if tag(c) == "binary"), None)
                        if kind is None or b is None or not (b.text or "").strip():
                            continue
                        arrays[kind] = core.decode_binary(a, b.text)
                if start is not None and len(arrays) == 2 and len(arrays["mz"]) == len(arrays["int"]):
                    lvl = int(cv["MS:1000511"].get("value")) if "MS:1000511" in cv else 1
                    pol = 1 if "MS:1000130" in cv else -1 if "MS:1000129" in cv else 0
                    mzs, its = arrays["mz"].astype(float), arrays["int"].astype("f4")
                    if "MS:1000128" in cv:  # Profil-Spektrum
                        mzs, its = core.centroid_profile(mzs, its)
                    rows.append((start, lvl, pol, prec, mzs, its))
                el.clear()
    except (ET.ParseError, EOFError, OSError, zlib.error) as e:
        raise ValueError(f"mzML nicht lesbar ({Path(path).name}): {e}") from e
    return _build(rows)


def read_aia_run(path: Path) -> Run:
    """AIA/ANDI-MS: Scan-Zeiten aus ``scan_acquisition_time`` (Sekunden, laut ASTM E2077)."""
    nc = core._netcdf(path)
    try:
        v = nc.variables
        if "mass_values" not in v or "scan_acquisition_time" not in v:
            raise ValueError(f"{Path(path).name}: AIA-MS ohne Scan-Zeiten")
        scale = lambda var: np.asarray(var[:], dtype=float) * float(getattr(var, "scale_factor", 1.0))  # noqa: E731
        mz, inten = scale(v["mass_values"]), scale(v["intensity_values"])
        starts = np.asarray(v["scan_index"][:], dtype=int) if "scan_index" in v else np.array([0])
        times = np.asarray(v["scan_acquisition_time"][:], dtype=float)
    finally:
        nc.close()
    bounds = list(starts) + [len(mz)]
    # shortcut: Stufe 1 und unbekannte Polarität für alle Scans; nachrüsten bei AIA-MS/MS-Läufen
    rows = [(times[k], 1, 0, np.nan, mz[bounds[k]:bounds[k + 1]], inten[bounds[k]:bounds[k + 1]].astype("f4"))
            for k in range(min(len(starts), len(times)))]
    return _build(rows)


def read_run(path: Path) -> Run:
    """Lauf aus mzXML, mzML(.gz) oder AIA-CDF; sonst ``ValueError`` (dann ist es kein Lauf mit Zeitachse)."""
    name = Path(path).name.lower()
    if name.endswith(".mzxml"):
        return read_mzxml_run(path)
    if name.endswith((".mzml", ".mzml.gz")):
        return read_mzml_run(path)
    if name.endswith(".cdf"):
        return read_aia_run(path)
    raise ValueError(f"{Path(path).name}: kein Lauf mit Zeitachse")
