"""Cyclovoltammetrie ohne GUI: Voltammogramm lesen (Reihenfolge bleibt), Hin-/Rücklauf trennen, anodische und
kathodische Peaks, Redoxpaare mit E1/2 und ΔEp, Bezug auf Fc/Fc⁺, HOMO/LUMO aus den Onsets, Experimentalzeile."""

from __future__ import annotations

import re
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from .. import tabelle


def _head(path: Path, n: int = 4096) -> str:
    with open(path, "rb") as f:
        return f.read(n).decode("cp1252", errors="replace").lstrip("\ufeff")


def sniff(path: Path) -> bool:
    """Gamry-DTA (erste Zeile EXPLAIN, Technik CV/LSV; Bruker-EPR-.DTA ist binär), BioLogic-MPT (EC-Lab, Voltammetrie)
    oder CH-Instruments-Text (Kopf mit Init E und Potential/V, Current/A). Reines CSV/TXT: False."""
    try:
        path = Path(path)
        if not path.is_file():
            return False
        h, ext = _head(path), path.suffix.lower()
        if ext == ".dta" and h.startswith("EXPLAIN"):
            m = re.search(r"^TAG\t(\w+)", h, re.M)
            return bool(m) and m.group(1).upper() in ("CV", "LSV")
        if ext == ".mpt" and h.startswith("EC-Lab ASCII FILE"):
            return "Voltammetry" in h
        return ext == ".txt" and "Init E (V)" in h and bool(re.search(r"Potential/V,\s*Current/A", h))
    except Exception:
        return False


CURRENT_COLUMN = r"current|^i\b|\(a\)|/ ?a\b|µa|ua|ma\b"  # Spaltenkopf des Stroms (klein geschrieben)


def _num(c: str) -> float:
    return float(c.strip().replace(",", "."))


def _gamry(text: str, name: str) -> tuple[np.ndarray, np.ndarray]:
    """Gamry-DTA: alle CURVEn-Tabellen (Spaltenkopf, Einheitenzeile, Daten) hintereinander; Vf (sonst Vm) und Im in A."""
    tag = re.search(r"^TAG\t(\w+)", text, re.M)
    if not tag or tag.group(1).upper() not in ("CV", "LSV"):
        raise ValueError(f"{name}: Gamry-Technik {tag.group(1) if tag else 'unbekannt'} – nur CV und LSV werden gelesen")
    rows, cols, skip = [], None, 0
    for line in text.splitlines():
        if re.match(r"CURVE\d+\tTABLE", line):
            cols, skip = [], 2  # Spaltenkopf + Einheitenzeile folgen
        elif cols is not None and line.startswith("\t"):
            cells = line.split("\t")[1:]
            if skip == 2:
                cols, skip = cells, 1
                if "Im" not in cols or not ({"Vf", "Vm"} & set(cols)):
                    raise ValueError(f"{name}: Spalten Vf/Vm und Im fehlen")
            elif skip == 1:
                skip = 0
            else:
                ev, ii = cols.index("Vf" if "Vf" in cols else "Vm"), cols.index("Im")
                try:
                    rows.append((_num(cells[ev]), _num(cells[ii])))
                except (ValueError, IndexError):
                    pass
        elif cols is not None and line.strip():
            cols = None  # nächster Block (z. B. EXPERIMENTABORTED)
    if len(rows) < 10:
        raise ValueError(f"Keine Potential- und Stromdaten in {name}")
    a = np.array(rows)
    return a[:, 0], a[:, 1]


def _mpt(text: str, name: str) -> tuple[np.ndarray, np.ndarray]:
    """BioLogic EC-Lab-Textexport: ``Nb header lines : N``, die letzte Kopfzeile nennt die Spalten (Ewe/V, <I>/mA …).
    Potential in V, Strom in A (aus der Einheit im Spaltennamen umgerechnet)."""
    lines = text.splitlines()
    m = re.search(r"Nb header lines\s*:\s*(\d+)", "\n".join(lines[:3]))
    if not m or int(m.group(1)) < 3 or int(m.group(1)) > len(lines):
        raise ValueError(f"{name}: Kopfzeilenzahl (Nb header lines) fehlt oder ist ungültig")
    n = int(m.group(1))
    if "Voltammetry" not in "\n".join(lines[:n]):
        raise ValueError(f"{name}: keine Voltammetrie-Messung (nur CV und LSV werden gelesen)")
    cols = lines[n - 1].split("\t")
    e = next((k for k, c in enumerate(cols) if re.match(r"<?Ewe>?/(m?V)$", c.strip())), None)
    i = next((k for k, c in enumerate(cols) if re.match(r"<?I>?/[pnµu]?m?A$", c.strip().replace("\xb5", "µ"))), None)
    if e is None or i is None:
        raise ValueError(f"{name}: Spalten Ewe/V und I/mA fehlen")
    e_f = 1e-3 if cols[e].strip().endswith("mV") else 1.0
    i_f = {"A": 1.0, "mA": 1e-3, "µA": 1e-6, "uA": 1e-6, "nA": 1e-9, "pA": 1e-12}[cols[i].strip().split("/")[1]]
    rows = []
    for line in lines[n:]:
        cells = line.split("\t")
        try:
            rows.append((_num(cells[e]) * e_f, _num(cells[i]) * i_f))
        except (ValueError, IndexError):
            continue
    if len(rows) < 10:
        raise ValueError(f"Keine Potential- und Stromdaten in {name}")
    a = np.array(rows)
    return a[:, 0], a[:, 1]


def load(path: Path) -> tuple[np.ndarray, np.ndarray]:
    """Potential (V) und Strom in Messreihenfolge – nicht sortieren, sonst gehen Hin- und Rücklauf durcheinander.
    Spalten über die Kopfzeile (Potential/E/WE…, Current/I…), sonst die ersten beiden. mV wird in V umgerechnet.
    Gamry-.DTA (CV/LSV) und BioLogic-.mpt (Voltammetrie) werden an ihrem Kopf erkannt (Strom dann in A)."""
    h = _head(Path(path))
    if h.startswith("EXPLAIN") or h.startswith("EC-Lab ASCII FILE"):
        text = Path(path).read_bytes().decode("cp1252", errors="replace").lstrip("\ufeff")
        return (_gamry if h.startswith("EXPLAIN") else _mpt)(text, Path(path).name)
    e_col, i_col, mv, header, rows = 0, 1, False, False, []
    text = tabelle.read_text(path)
    b = tabelle.block(text)
    for line in text.splitlines() if b is None else b.head:
        sep = "\t" if "\t" in line else ";" if ";" in line else "," if "," in line else None
        cells = [c.strip().strip('"') for c in line.split(sep)]
        if sep != ",":
            cells = [c.replace(",", ".") for c in cells]
        try:
            # mit Kopfzeile nur ihre beiden Spalten lesen: Notizen daneben dürfen die Zeile nicht kosten
            vals = ([float(cells[k]) if cells[k] else np.nan for k in (e_col, i_col)] if header
                    else [float(c) for c in cells if c])
        except (ValueError, IndexError):
            low = [c.lower() for c in cells]
            e = [k for k, c in enumerate(low) if re.search(r"potential|^e\b|^we|volt|\(v\)|/ ?v\b|\(mv\)|/ ?mv\b", c)]
            i = [k for k, c in enumerate(low) if re.search(CURRENT_COLUMN, c) and k not in e]
            if e and i:
                if not header:
                    rows = []  # Zahlenzeilen über dem Kopf (z. B. Vorschübe) sind keine Messwerte
                e_col, i_col, mv, header = e[0], i[0], "mv" in low[e[0]], True
            continue
        pair = vals if header else [vals[k] for k in (e_col, i_col) if k < len(vals)]
        if len(pair) == 2 and np.isfinite(pair).all():
            rows.append(tuple(pair))
    a = np.array(rows, dtype=float).reshape(-1, 2)
    if b is not None and max(e_col, i_col) < b.a.shape[1]:
        a = np.concatenate([a, b.a[:, [e_col, i_col]]])
    if len(a) < 10:
        raise ValueError(f"Keine Potential- und Stromspalte in {path}")
    return (a[:, 0] / 1000 if mv else a[:, 0]), a[:, 1]


def sweeps(e: np.ndarray) -> list[slice]:
    """Abschnitte gleicher Laufrichtung (Umkehrpunkte), Rauschen der Potentialrampe geglättet."""
    e = np.asarray(e, dtype=float)
    d = np.sign(np.convolve(np.diff(e), np.ones(5) / 5, mode="same"))
    d[d == 0] = 1
    cut = [0] + [k + 1 for k in np.nonzero(np.diff(d))[0]] + [len(e) - 1]
    # zu kurze/verrauschte Rampe: alles als ein Abschnitt, damit nie eine leere Liste entsteht
    return [slice(a, b + 1) for a, b in zip(cut[:-1], cut[1:]) if b - a > 5] or [slice(0, len(e))]


@dataclass
class Peak:
    e: float  # V
    i: float  # über der Grundlinie des Abschnitts
    anodic: bool
    onset: float | None = None


def peaks(e: np.ndarray, i: np.ndarray, rel: float = 0.1, cycle: int = 1) -> list[Peak]:
    """Peaks im Zyklus ``cycle`` (1 = erster vollständiger: ein Hin- und ein Rücklauf). Anodisch: Strommaxima auf
    steigendem Potential; kathodisch: Minima auf fallendem. Grundlinie: Gerade vom Beginn des Abschnitts
    (kapazitiver Strom). Ein Gegenpeak zu einem Peak ohne Partner (höchstens 0,3 V daneben) genügt mit der halben Schwelle
    und dem Zehnfachen des Rauschens (Spitze zu Spitze im Rücklauf etwa das 7-Fache):
    auf geneigtem Untergrund ist seine Prominenz kleiner als seine Höhe – shortcut: lineare Grundlinie, bei stark geneigtem Untergrund Werte nur näherungsweise."""
    from scipy.signal import find_peaks
    e, i = np.asarray(e, dtype=float), np.asarray(i, dtype=float)
    sw = sweeps(e)
    k = 2 * (cycle - 1)
    sel = sw[k:k + 2] or sw[:2]
    span = float(np.ptp(i)) or 1.0
    out, weak = [], []
    for s in sel:
        es, cur = e[s], i[s]
        up = bool(es[-1] > es[0])
        z = cur if up else -cur
        base = z[: max(3, len(z) // 20)].mean()
        n = len(z)
        idx, prop = find_peaks(z, prominence=rel * span / 2, distance=max(1, n // 50))
        noise = 1.4826 * np.median(np.abs(np.diff(z, 2))) / np.sqrt(6) if n > 2 else 0.0
        for j, prominence in zip(idx, prop["prominences"]):
            h = z[j] - base
            # Onset: steilste Stelle vor dem Peak, Tangente ∩ Grundlinie
            keep = np.r_[True, np.diff(es[: j + 1]) != 0]  # gerundete Potentiale doppeln sich: sonst Division durch 0
            xs, zs = es[: j + 1][keep], z[: j + 1][keep]
            on = None
            if len(xs) > 1:
                d = np.gradient(zs, xs)
                m = int(np.argmax(np.abs(d)))
                on = float(xs[m] - (zs[m] - base) / d[m]) if d[m] else None
            if prominence >= rel * span or prominence >= 10 * noise:
                (out if prominence >= rel * span else weak).append(Peak(float(es[j]), float(h if up else -h), up, on))
    lone = [p for p in out if not any(q.anodic != p.anodic and abs(q.e - p.e) <= 0.3 for q in out)]
    for p in lone:
        near = [q for q in weak if q.anodic != p.anodic and abs(q.e - p.e) <= 0.3]
        if near and (best := min(near, key=lambda q: abs(q.e - p.e))) not in out:
            out.append(best)
    return sorted(out, key=lambda p: p.e)


@dataclass
class Couple:
    epa: float | None
    epc: float | None
    ipa: float | None
    ipc: float | None

    @property
    def e_half(self) -> float | None:
        return (self.epa + self.epc) / 2 if self.epa is not None and self.epc is not None else None

    @property
    def dep_mv(self) -> float | None:
        return 1000 * (self.epa - self.epc) if self.e_half is not None else None

    @property
    def ratio(self) -> float | None:
        return abs(self.ipc / self.ipa) if self.ipa and self.ipc else None

    @property
    def kind(self) -> str:
        if self.e_half is None:
            return "irreversibel"
        return "reversibel" if self.dep_mv <= 90 and 0.8 <= (self.ratio or 0) <= 1.2 else "quasireversibel"


def couples(pk: list[Peak], max_sep: float = 0.3) -> list[Couple]:
    """Anodische und kathodische Peaks zu Redoxpaaren (Epc < Epa, Abstand ≤ ``max_sep`` V, nächste zuerst)."""
    an = [p for p in pk if p.anodic]
    ca = [p for p in pk if not p.anodic]
    pairs = sorted(((a.e - c.e, a, c) for a in an for c in ca if 0 <= a.e - c.e <= max_sep), key=lambda t: t[0])
    used: set[int] = set()
    out = []
    for _, a, c in pairs:
        if id(a) in used or id(c) in used:
            continue
        used |= {id(a), id(c)}
        out.append(Couple(a.e, c.e, a.i, c.i))
    out += [Couple(p.e, None, p.i, None) for p in an if id(p) not in used]
    out += [Couple(None, p.e, None, p.i) for p in ca if id(p) not in used]
    return sorted(out, key=lambda c: c.e_half if c.e_half is not None else (c.epa if c.epa is not None else c.epc))


def frontier(pk: list[Peak], offset: float = 4.8, ref: float = 0.0) -> tuple[float | None, float | None]:
    """HOMO/LUMO (eV) aus dem ersten Oxidations- bzw. Reduktionsonset gegen Fc/Fc⁺ (``ref`` = E1/2 Fc im selben
    Aufbau): E = −(E_onset − ref + ``offset``). Oxidation = Prozess über 0 V vs Fc, Reduktion = darunter; die
    Rückwelle eines Paares zählt nicht als eigener Prozess. shortcut: Fc-Niveau 4,8 eV (Literatur: 4,8–5,1 eV)."""
    back: set[float] = set()  # Rückwellen: kathodisch bei Oxidationspaaren, anodisch bei Reduktionspaaren
    for c in couples(pk):
        if c.e_half is not None:
            back.add(c.epc if c.e_half - ref >= -0.05 else c.epa)  # ± 50 mV um Fc: das Ferrocen selbst
    ox = [p.onset for p in pk if p.anodic and p.onset is not None and p.e not in back and p.e - ref >= -0.05]
    red = [p.onset for p in pk if not p.anodic and p.onset is not None and p.e not in back and p.e - ref < -0.05]
    homo = -(min(ox) - ref + offset) if ox else None
    lumo = -(max(red) - ref + offset) if red else None
    return homo, lumo


def exp_line(cs: list[Couple], ref: float = 0.0, ref_name: str = "Fc/Fc⁺", conditions: str = "",
             rate_mv_s: float = 100.0) -> str:
    """'CV (0.1 M nBu4NPF6, CH2Cl2, 100 mV s⁻¹; vs Fc/Fc⁺): E1/2 = 0.45 V (ΔEp = 68 mV), Epa = 1.10 V (irrev.)'."""
    if not cs:
        return ""
    parts = []
    for c in cs:
        if c.e_half is not None:
            parts.append(f"E1/2 = {round(c.e_half - ref, 2) + 0.0:.2f} V (ΔEp = {c.dep_mv:.0f} mV)")
        elif c.epa is not None:
            parts.append(f"Epa = {round(c.epa - ref, 2) + 0.0:.2f} V (irrev.)")
        else:
            parts.append(f"Epc = {round(c.epc - ref, 2) + 0.0:.2f} V (irrev.)")
    cond = ", ".join(p for p in (conditions.strip(), f"{rate_mv_s:g} mV s⁻¹") if p)
    return f"CV ({cond}; vs {ref_name}): " + ", ".join(parts)


# ------------------------------------------------------------------ Achsen (nur Darstellung)

CURRENT_UNITS = {"A": 1.0, "mA": 1e-3, "µA": 1e-6, "nA": 1e-9}


def current_factor(path: Path) -> float | None:
    """Faktor der Stromwerte aus ``load`` nach A; None, wenn die Datei keine Einheit nennt. Gamry/BioLogic liefert
    ``load`` schon in A, sonst zählt die Einheit im Spaltenkopf („I (µA)“, „Current/A“)."""
    h = _head(Path(path))
    if h.startswith("EXPLAIN") or h.startswith("EC-Lab ASCII FILE"):
        return 1.0
    path = Path(path)
    if path.suffix.lower() == ".xlsx" or path.read_bytes()[:2] in (b"\xff\xfe", b"\xfe\xff"):
        text = tabelle.read_text(path)
    else:
        raw = path.read_bytes()
        try:
            text = raw.decode("utf-8-sig")
        except UnicodeDecodeError:  # Geräte-CSVs unter Windows oft cp1252 (µ = 0xB5)
            text = raw.decode("cp1252", errors="replace")
    factors = {"µa": 1e-6, "μa": 1e-6, "ua": 1e-6, "na": 1e-9, "pa": 1e-12, "ma": 1e-3, "a": 1.0}
    lines = text.splitlines()
    for k, line in enumerate(lines):
        sep = "\t" if "\t" in line else ";" if ";" in line else ","
        cols = [c.strip().lower() for c in line.split(sep)]
        j = next((j for j, c in enumerate(cols) if re.search(CURRENT_COLUMN, c)), None)
        if j is not None:
            unit = re.search(r"[(/\[]\s*(µa|μa|ua|na|pa|ma|a)\b", cols[j])
            if unit:
                return factors[unit[1]]
            # Einheit in der Zeile darunter (Tabellenblätter: „Current“ über „A“)
            below = lines[k + 1].split(sep) if k + 1 < len(lines) else []
            return factors.get(below[j].strip().lower().strip("()[]")) if j < len(below) else None
    return None


def column_pairs(path: Path) -> int:
    """Zahl der nebeneinanderstehenden Potential/Strom-Paare im Tabellenkopf (``load`` liest nur das erste)."""
    for line in tabelle.read_text(path).splitlines()[:40]:
        sep = "\t" if "\t" in line else ";" if ";" in line else ","
        cols = [c.strip().lower() for c in line.split(sep)]
        n = sum(bool(re.search(r"potential|\(v\)|/ ?v\b", c)) for c in cols)
        m = sum(bool(re.search(CURRENT_COLUMN, c)) for c in cols)
        if n and m:
            return min(n, m)
    return 1


def auto_unit(max_abs_a: float) -> str:
    """Einheit, in der der größte Strombetrag zwischen 1 und 1000 liegt (nA als kleinste)."""
    return next((u for u, f in CURRENT_UNITS.items() if max_abs_a >= f), "nA")


def current_scale(unit: str, factor: float, area_cm2: float = 0.0) -> float:
    """Multiplikator Datei → Anzeige. ``unit``: Schlüssel aus CURRENT_UNITS oder „mA cm⁻²“ (Stromdichte)."""
    if unit == "mA cm⁻²":
        return factor * 1e3 / area_cm2
    return factor / CURRENT_UNITS[unit]
